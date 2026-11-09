#include <silex/class_group.hpp>
#include <silex/embedding.hpp>
#include <silex/flint/arb.hpp>
#include <silex/flint/arb_mat.hpp>
#include <silex/flint/fmpq_poly.hpp>
#include <silex/flint/fmpz_lll.hpp>
#include <silex/ideal_factorization.hpp>
#include <silex/order_element.hpp>
#include <silex/order_unit.hpp>
#include <silex/prime_ideal.hpp>
#include <silex/relation.hpp>
#include <silex/residue_field.hpp>
#include <silex/zeta.hpp>

#include "class_group/class_group_certification_internal.hpp"
#include "class_group/class_group_internal.hpp"
#include "class_group/lll_relation_search_internal.hpp"
#include "class_group/relation_candidate_internal.hpp"
#include "class_group/relation_factor_base_plan_internal.hpp"
#include "class_group/relation_saturation_internal.hpp"
#include "class_group/relation_search_internal.hpp"
#include "factor_base/factor_base_internal.hpp"
#include "ideal_factorization/ideal_factorization_internal.hpp"
#include "ideal/ideal_access_internal.hpp"
#include "order/order_internal.hpp"
#include "order_unit/class_unit_transaction_internal.hpp"
#include "order_unit/compute_internal.hpp"
#include "relation/relation_internal.hpp"
#include "test_hook_access.hpp"
#include "test_support.hpp"
#include "zeta/zeta_internal.hpp"

#include <flint/nmod_mat.h>

#include <cassert>
#include <cstring>
#include <initializer_list>
#include <optional>
#include <type_traits>
#include <utility>
#include <vector>

static_assert(std::is_nothrow_default_constructible_v<
              silex::ClassGroupContext>);
static_assert(std::is_nothrow_move_constructible_v<
              silex::ClassGroupContext>);
static_assert(std::is_nothrow_move_assignable_v<silex::ClassGroupContext>);
static_assert(std::is_nothrow_destructible_v<silex::ClassGroupContext>);

template <typename Options>
concept CandidateOptionsAccepted = requires(
        silex::ClassGroupContext& context,
        const silex::Order& order,
        silex::flint::FmpzConstRef bound,
        const Options& options) {
    context.compute_candidate(order, bound, options);
};

template <typename Options>
concept HasRelationSearchPolicyKnob = requires(Options& options) {
    options.coordinate_search_radius;
} || requires(Options& options) {
    options.ideal_search_radius;
} || requires(Options& options) {
    options.target_relation_kernel_units;
} || requires(Options& options) {
    options.post_finite_refinement_phase_budget;
};

template <typename Options>
concept HasRequestedCertification = requires(Options& options) {
    options.requested_certification;
};

static_assert(CandidateOptionsAccepted<silex::ClassGroupCandidateOptions>);
static_assert(!CandidateOptionsAccepted<silex::ClassGroupComputeOptions>);
static_assert(!HasRelationSearchPolicyKnob<
              silex::ClassGroupCandidateOptions>);
static_assert(!HasRelationSearchPolicyKnob<silex::ClassGroupComputeOptions>);
static_assert(!HasRequestedCertification<silex::ClassGroupCandidateOptions>);
static_assert(HasRequestedCertification<silex::ClassGroupComputeOptions>);

namespace {
namespace sflint = silex::flint;
using CertificationAccess = silex::detail::ClassGroupCertificationAccess;

void poly_x(sflint::FmpqPoly& polynomial) noexcept {
    sflint::fmpq_poly_zero(polynomial);
    sflint::fmpq_poly_set_coeff_si(polynomial, 1, 1);
}

silex::NumberField degree_one_field() noexcept {
    sflint::FmpqPoly polynomial;
    poly_x(polynomial);

    return silex::test::field_by_polynomial(
        sflint::FmpqPolyConstRef(polynomial));
}

silex::NumberField quadratic_field(slong radicand) noexcept {
    return silex::test::quadratic_field(radicand);
}

silex::NumberField shifted_quadratic_field(slong c1, slong c0) noexcept {
    sflint::FmpqPoly polynomial;
    sflint::fmpq_poly_zero(polynomial);
    sflint::fmpq_poly_set_coeff_si(polynomial, 2, 1);
    sflint::fmpq_poly_set_coeff_si(polynomial, 1, c1);
    sflint::fmpq_poly_set_coeff_si(polynomial, 0, c0);

    return silex::test::field_by_polynomial(
        sflint::FmpqPolyConstRef(polynomial));
}

silex::NumberField cubic_field(slong c1, slong c0) noexcept {
    sflint::FmpqPoly polynomial;
    sflint::fmpq_poly_zero(polynomial);
    sflint::fmpq_poly_set_coeff_si(polynomial, 3, 1);
    sflint::fmpq_poly_set_coeff_si(polynomial, 1, c1);
    sflint::fmpq_poly_set_coeff_si(polynomial, 0, c0);

    return silex::test::field_by_polynomial(
        sflint::FmpqPolyConstRef(polynomial));
}

silex::NumberField quintic_field(slong c3,
                                 slong c2,
                                 slong c1,
                                 slong c0) noexcept {
    sflint::FmpqPoly polynomial;
    sflint::fmpq_poly_zero(polynomial);
    sflint::fmpq_poly_set_coeff_si(polynomial, 5, 1);
    sflint::fmpq_poly_set_coeff_si(polynomial, 3, c3);
    sflint::fmpq_poly_set_coeff_si(polynomial, 2, c2);
    sflint::fmpq_poly_set_coeff_si(polynomial, 1, c1);
    sflint::fmpq_poly_set_coeff_si(polynomial, 0, c0);

    return silex::test::field_by_polynomial(
        sflint::FmpqPolyConstRef(polynomial));
}

bool set_fmpz_si(sflint::Fmpz& out, slong value) noexcept {
    sflint::fmpz_set_si(sflint::FmpzRef(out), value);
    return true;
}

bool class_group_bound_at_least_two(sflint::Fmpz& out,
                                    const silex::Order& order) noexcept {
    if (!silex::factor_base_class_group_bound(sflint::FmpzRef(out), order)) {
        return false;
    }
    if (sflint::fmpz_cmp_ui(sflint::FmpzConstRef(out), 2) < 0) {
        sflint::fmpz_set_ui(sflint::FmpzRef(out), 2);
    }
    return true;
}

silex::ClassGroupContext degree_one_class_group_context() noexcept {
    silex::NumberField field = degree_one_field();
    silex::Order order = silex::test::equation_order(field);

    silex::ClassGroupContext context(order);
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 2));
    assert(context.build_factor_base(sflint::FmpzConstRef(bound)));
    return context;
}

bool mat_entry_is_si(const sflint::FmpzMat& matrix,
                     slong row,
                     slong col,
                     slong value) noexcept {
    return sflint::fmpz_equal_si(
            sflint::fmpz_mat_entry(matrix, row, col), value);
}

bool context_relation_rows_match_exact_generators(
        const silex::ClassGroupContext& context) noexcept {
    const silex::FactorBase* base = context.factor_base();
    const silex::Order* order = context.parent();
    if (base == nullptr || order == nullptr || order->parent() == nullptr ||
        context.generator_count() != base->length()) {
        return false;
    }

    sflint::FmpzMat rows(context.relation_count(), base->length());
    if (!context.relations(sflint::FmpzMatRef(rows))) {
        return false;
    }

    silex::Element generator(*order->parent());
    silex::Relation exact(*base);
    sflint::FmpzMat exact_row(1, base->length());
    for (slong i = 0; i < context.relation_count(); ++i) {
        if (!context.relation_generator(generator, i) ||
            !exact.set_generator(generator) ||
            !exact.exponents(sflint::FmpzMatRef(exact_row))) {
            return false;
        }
        for (slong j = 0; j < base->length(); ++j) {
            if (!sflint::fmpz_equal(
                        sflint::fmpz_mat_entry(
                                sflint::FmpzMatConstRef(rows), i, j),
                        sflint::fmpz_mat_entry(
                                sflint::FmpzMatConstRef(exact_row), 0, j))) {
                return false;
            }
        }
    }
    return true;
}

void assert_unknown_class_group_certification(
        const silex::ClassGroupContext& context) noexcept {
    assert(context.certification_status() ==
           silex::CertificationMode::unknown);
    assert(context.factor_base_generation_checked_status() ==
           silex::ProofState::not_checked);
    assert(context.relation_saturation_status() ==
           silex::ProofState::not_checked);
    assert(context.analytic_class_regulator_status() ==
           silex::ProofState::not_checked);
    assert(context.unit_proof_status() == silex::ProofState::not_checked);
    assert(context.regulator_proof_status() ==
           silex::ProofState::not_checked);
}

void assert_proven_class_group_certification(
        const silex::ClassGroupContext& context) noexcept {
    assert(context.certification_status() ==
           silex::CertificationMode::proven);
    assert(context.factor_base_generation_status() ==
           silex::ProofState::verified);
    assert(context.factor_base_generation_checked_status() ==
           silex::ProofState::verified);
    assert(context.relation_saturation_status() ==
           silex::ProofState::verified);
    assert(context.unit_proof_status() == silex::ProofState::verified);
    assert(context.regulator_proof_status() ==
           silex::ProofState::verified);
}

int test_certification_metadata_defaults_and_invalidation() {
    silex::ClassGroupContext empty;
    assert_unknown_class_group_certification(empty);
    assert(empty.relation_saturation_record_count() == 0);

    sflint::Fmpz ell;
    silex::ProofState status = silex::ProofState::verified;
    assert(set_fmpz_si(ell, 77));
    assert(!empty.relation_saturation_record(
            sflint::FmpzRef(ell), status, 0));
    assert(sflint::fmpz_equal_si(ell, 77));
    assert(status == silex::ProofState::verified);

    silex::NumberField field = degree_one_field();
    silex::Order order;
    order = silex::test::equation_order(field);

    silex::ClassGroupContext context(order);
    assert_unknown_class_group_certification(context);
    assert(context.relation_saturation_record_count() == 0);

    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 2));
    assert(context.build_factor_base(sflint::FmpzConstRef(bound)));
    assert_unknown_class_group_certification(context);
    assert(context.relation_saturation_record_count() == 0);

    const silex::FactorBase* base = context.factor_base();
    assert(base != nullptr);
    silex::Relation relation(*base);
    silex::Element alpha(field);
    assert(alpha.set_si(4));
    assert(relation.set_generator(alpha));
    assert(context.append_relation(relation));
    assert(!context.has_presentation());
    assert_unknown_class_group_certification(context);

    assert(context.publish_presentation());
    assert(context.has_presentation());
    assert_unknown_class_group_certification(context);
    assert(context.relation_saturation_record_count() == 0);
    assert(set_fmpz_si(ell, 77));
    status = silex::ProofState::verified;
    assert(!context.relation_saturation_record(
            sflint::FmpzRef(ell), status, 0));
    assert(sflint::fmpz_equal_si(ell, 77));
    assert(status == silex::ProofState::verified);

    assert(alpha.set_si(2));
    assert(relation.set_generator(alpha));
    assert(context.append_relation(relation));
    assert(!context.has_presentation());
    assert_unknown_class_group_certification(context);
    assert(context.relation_saturation_record_count() == 0);

    return 0;
}

int test_factor_base_generation_metadata() {
    silex::NumberField field = quadratic_field(-5);
    silex::Order equation_order;
    silex::Order maximal_order(field);
    equation_order = silex::test::equation_order(field);
    assert(maximal_order.maximal_order(equation_order));
    assert(maximal_order.is_maximal());

    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 2));

    silex::ClassGroupCandidateOptions options;
    options.max_candidates = 128;
    options.max_relations = 16;

    silex::ClassGroupContext context;
    assert(context.compute_candidate(maximal_order,
                                     sflint::FmpzConstRef(bound), options));
    assert(context.has_presentation());
    assert(context.factor_base_generation_status() ==
           silex::ProofState::verified);
    assert(context.factor_base_generation_checked_status() ==
           silex::ProofState::not_checked);

    sflint::Fmpz value;
    assert(context.factor_base_build_bound(sflint::FmpzRef(value)));
    assert(sflint::fmpz_equal_si(value, 2));
    assert(context.factor_base_generation_bound(sflint::FmpzRef(value)));
    assert(sflint::fmpz_equal_si(value, 2));
    assert(!context.factor_base_generation_checked_bound(
            sflint::FmpzRef(value)));
    assert(context.factor_base_generation_record_count() == 0);

    assert(context.check_factor_base_generation_bound(
            sflint::FmpzConstRef(bound)));
    assert(context.factor_base_generation_checked_status() ==
           silex::ProofState::verified);
    assert(context.factor_base_generation_checked_bound(
            sflint::FmpzRef(value)));
    assert(sflint::fmpz_equal_si(value, 2));
    assert(context.factor_base_generation_record_count() == 1);

    silex::ProofState status = silex::ProofState::not_checked;
    assert(context.factor_base_generation_record(
            sflint::FmpzRef(value), status, 0));
    assert(sflint::fmpz_equal_si(value, 2));
    assert(status == silex::ProofState::verified);
    auto generation_record = context.factor_base_generation_record(0);
    assert(generation_record.has_value());
    assert(sflint::fmpz_equal_si(generation_record->p, 2));
    assert(generation_record->status == silex::ProofState::verified);
    assert(!context.factor_base_generation_record(
            sflint::FmpzRef(value), status, 1));
    assert(!context.factor_base_generation_record(1).has_value());

    assert(set_fmpz_si(bound, 3));
    assert(!context.check_factor_base_generation_bound(
            sflint::FmpzConstRef(bound)));
    assert(context.factor_base_generation_checked_status() ==
           silex::ProofState::unavailable);
    assert(context.factor_base_generation_checked_bound(
            sflint::FmpzRef(value)));
    assert(sflint::fmpz_equal_si(value, 3));
    assert(context.factor_base_generation_record_count() == 0);

    return 0;
}

int test_factor_base_honesty_receipt_requires_canonical_bound() {
    using CertificationAccess =
            silex::detail::ClassGroupCertificationAccess;

    silex::NumberField field = quadratic_field(-5);
    silex::Order equation_order = silex::test::equation_order(field);
    silex::Order maximal_order(field);
    assert(maximal_order.maximal_order(equation_order));
    assert(maximal_order.is_maximal());

    sflint::Fmpz build_bound;
    assert(set_fmpz_si(build_bound, 2));
    silex::ClassGroupCandidateOptions options;
    options.max_candidates = 128;
    options.max_relations = 16;

    silex::ClassGroupContext context;
    assert(context.compute_candidate(
            maximal_order, sflint::FmpzConstRef(build_bound), options));
    assert(context.has_presentation());
    assert(context.factor_base_generation_status() ==
           silex::ProofState::verified);
    assert(context.factor_base_generation_checked_status() ==
           silex::ProofState::not_checked);

    sflint::Fmpz coverage_bound;
    sflint::Fmpz checked_bound;
    assert(set_fmpz_si(coverage_bound, 1));
    assert(!CertificationAccess::record_factor_base_honesty_proof(
            context, sflint::FmpzConstRef(coverage_bound)));
    assert(context.factor_base_generation_status() ==
           silex::ProofState::verified);
    assert(context.factor_base_generation_checked_status() ==
           silex::ProofState::not_checked);
    assert(!context.factor_base_generation_checked_bound(
            sflint::FmpzRef(checked_bound)));

    assert(set_fmpz_si(coverage_bound, 3));
    assert(CertificationAccess::record_factor_base_honesty_proof(
            context, sflint::FmpzConstRef(coverage_bound)));
    assert(context.factor_base_generation_status() ==
           silex::ProofState::verified);
    assert(context.factor_base_generation_checked_status() ==
           silex::ProofState::verified);
    assert(context.factor_base_generation_checked_bound(
            sflint::FmpzRef(checked_bound)));
    assert(sflint::fmpz_equal_si(checked_bound, 2));
    return 0;
}

int test_append_and_publish() {
    silex::NumberField field = degree_one_field();
    silex::Order order;
    order = silex::test::equation_order(field);

    silex::ClassGroupContext context(order);
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 2));
    assert(context.build_factor_base(sflint::FmpzConstRef(bound)));
    assert(context.has_factor_base());
    assert(context.generator_count() == 1);
    assert(!context.has_presentation());

    const silex::FactorBase* base = context.factor_base();
    assert(base != nullptr);

    silex::Relation relation(*base);
    silex::Element alpha(field);
    assert(alpha.set_si(4));
    assert(relation.set_generator(alpha));
    assert(context.append_relation(relation));
    assert(context.relation_count() == 1);
    assert(context.relation_source_count(
                   silex::ClassGroupRelationSource::Supplied) == 1);
    assert(context.relation_source_count(
                   silex::ClassGroupRelationSource::Search) == 0);

    silex::ClassGroupRelationSource source =
            silex::ClassGroupRelationSource::Unknown;
    assert(context.relation_source(source, 0));
    assert(source == silex::ClassGroupRelationSource::Supplied);
    assert(!context.relation_source(source, 1));
    assert(source == silex::ClassGroupRelationSource::Supplied);

    sflint::FmpzMat rows(1, 1);
    assert(context.relations(sflint::FmpzMatRef(rows)));
    assert(mat_entry_is_si(rows, 0, 0, 2));
    auto owned_rows = context.relations();
    assert(owned_rows.has_value());
    assert(sflint::fmpz_mat_equal(*owned_rows, rows));
    assert(!context.has_presentation());

    assert(context.publish_presentation());
    assert(context.has_presentation());
    assert(context.invariant_count() == 1);

    sflint::Fmpz value;
    assert(context.invariant(sflint::FmpzRef(value), 0));
    assert(sflint::fmpz_equal_si(value, 2));
    auto owned_invariant = context.invariant(0);
    assert(owned_invariant.has_value());
    assert(sflint::fmpz_equal_si(*owned_invariant, 2));
    assert(context.order(sflint::FmpzRef(value)));
    assert(sflint::fmpz_equal_si(value, 2));
    auto owned_order = context.order();
    assert(owned_order.has_value());
    assert(sflint::fmpz_equal_si(*owned_order, 2));
    assert(context.relation_kernel_unit_count() == 0);

    silex::FiniteAbelianGroup presentation;
    assert(context.presentation(presentation));
    auto owned_presentation = context.presentation();
    assert(owned_presentation.has_value());
    assert(presentation.order(sflint::FmpzRef(value)));
    assert(sflint::fmpz_equal_si(value, 2));
    assert(owned_presentation->order(sflint::FmpzRef(value)));
    assert(sflint::fmpz_equal_si(value, 2));

    silex::Element generator(field);
    assert(context.relation_generator(generator, 0));
    assert(generator.equal_si(4));

    silex::PrimeIdeal prime(order);
    assert(context.factor_base_prime(prime, 0));
    assert(prime.rational_prime(sflint::FmpzRef(value)));
    assert(sflint::fmpz_equal_si(value, 2));

    sflint::FmpzMat invariant_rows(1, 1);
    assert(context.invariant_generator_matrix(
            sflint::FmpzMatRef(invariant_rows)));
    auto owned_invariant_rows = context.invariant_generator_matrix();
    assert(owned_invariant_rows.has_value());
    assert(sflint::fmpz_mat_equal(*owned_invariant_rows, invariant_rows));
    assert(sflint::fmpz_equal_si(
            sflint::fmpz_mat_entry(invariant_rows, 0, 0), 1) ||
           sflint::fmpz_equal_si(
                   sflint::fmpz_mat_entry(invariant_rows, 0, 0), -1));

    silex::FractionalIdeal invariant_generator(order);
    sflint::FmpzMat factor_row(1, 1);
    sflint::FmpzMat coords(1, 1);
    assert(context.invariant_generator(invariant_generator, 0));
    assert(silex::ideal_factor_over_base(sflint::FmpzMatRef(factor_row),
                                         invariant_generator, *base));
    assert(sflint::fmpz_equal(
            sflint::fmpz_mat_entry(sflint::FmpzMatConstRef(factor_row), 0, 0),
            sflint::fmpz_mat_entry(
                    sflint::FmpzMatConstRef(invariant_rows), 0, 0)));
    assert(context.ideal_class_coordinates(sflint::FmpzMatRef(coords),
                                           invariant_generator));
    assert(mat_entry_is_si(coords, 0, 0, 1));

    silex::FractionalIdeal principal_relation(order);
    assert(principal_relation.set_principal(alpha));
    assert(context.ideal_class_coordinates(sflint::FmpzMatRef(coords),
                                           principal_relation));
    assert(mat_entry_is_si(coords, 0, 0, 0));

    sflint::FmpzMat bad_coords(1, 2);
    sflint::fmpz_set_si(sflint::fmpz_mat_entry(bad_coords, 0, 0), 44);
    sflint::fmpz_set_si(sflint::fmpz_mat_entry(bad_coords, 0, 1), 45);
    assert(!context.ideal_class_coordinates(sflint::FmpzMatRef(bad_coords),
                                            invariant_generator));
    assert(mat_entry_is_si(bad_coords, 0, 0, 44));
    assert(mat_entry_is_si(bad_coords, 0, 1, 45));

    assert(alpha.set_si(3));
    silex::FractionalIdeal nonsmooth(order);
    assert(nonsmooth.set_principal(alpha));
    assert(!context.ideal_class_coordinates(sflint::FmpzMatRef(coords),
                                            nonsmooth));
    assert(mat_entry_is_si(coords, 0, 0, 0));

    silex::FractionalIdeal unset;
    assert(!context.invariant_generator(unset, 0));
    assert(!context.invariant_generator(invariant_generator, -1));
    assert(!context.invariant_generator(invariant_generator, 1));

    silex::FactoredElement power_witness(field);
    silex::Element witness_value(field);
    silex::FractionalIdeal witness_ideal(order);
    silex::FractionalIdeal expected_power(order);
    assert(context.invariant_generator_power_witness(power_witness, 0));
    assert(power_witness.evaluate(witness_value));
    assert(witness_ideal.set_principal(witness_value));
    assert(expected_power.pow_fmpz(invariant_generator,
                                  sflint::FmpzConstRef(value)));
    assert(witness_ideal.equal(expected_power));
    assert(!context.invariant_generator_power_witness(power_witness, -1));
    assert(!context.invariant_generator_power_witness(power_witness, 1));
    assert(!context.relation_kernel_unit(power_witness, 0));

    return 0;
}

int test_context_keeps_parent_order_alive() {
    silex::ClassGroupContext context = degree_one_class_group_context();
    assert(context.is_defined());
    assert(context.has_factor_base());
    assert(context.parent() != nullptr);
    assert(context.parent()->parent() != nullptr);
    assert(context.generator_count() == 1);

    silex::PrimeIdeal prime(*context.parent());
    assert(context.factor_base_prime(prime, 0));
    assert(silex::same_order_parent(prime.parent(), context.parent()));

    sflint::Fmpz rational_prime;
    assert(prime.rational_prime(sflint::FmpzRef(rational_prime)));
    assert(sflint::fmpz_equal_si(rational_prime, 2));

    return 0;
}

int test_append_rejects_wrong_factor_base() {
    silex::NumberField field = degree_one_field();
    silex::Order order;
    order = silex::test::equation_order(field);

    silex::ClassGroupContext context(order);
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 2));
    assert(context.build_factor_base(sflint::FmpzConstRef(bound)));

    silex::FactorBase copied_base(order);
    assert(copied_base.build(sflint::FmpzConstRef(bound)));
    silex::Relation copied_relation(copied_base);
    silex::Element alpha(field);
    assert(alpha.set_si(4));
    assert(copied_relation.set_generator(alpha));
    assert(context.append_relation(copied_relation));
    assert(context.relation_count() == 1);

    silex::FactorBase other_base(order);
    assert(set_fmpz_si(bound, 3));
    assert(other_base.build(sflint::FmpzConstRef(bound)));
    silex::Relation wrong_relation(other_base);
    assert(wrong_relation.set_generator(alpha));
    assert(!context.append_relation(wrong_relation));
    assert(context.relation_count() == 1);

    const silex::FactorBase* base = context.factor_base();
    assert(base != nullptr);
    silex::Relation relation(*base);
    assert(relation.set_generator(alpha));
    assert(context.append_relation(relation));
    assert(context.publish_presentation());
    assert(context.has_presentation());

    assert(alpha.set_si(2));
    assert(relation.set_generator(alpha));
    assert(context.append_relation(relation));
    assert(!context.has_presentation());
    assert(context.relation_count() == 2);

    return 0;
}

// Under the keep_nonduplicate policy (the LLL relation route's) an exact
// repeat of a stored row is skipped and counted, while a row that differs
// only in sign is not a duplicate and is kept.
int test_keep_nonduplicate_skips_exact_repeat_only() {
    using Access = silex::detail::ClassGroupRelationSearchAccess;
    silex::NumberField field = degree_one_field();
    silex::Order order;
    order = silex::test::equation_order(field);
    silex::ClassGroupContext context(order);
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 3));
    assert(context.build_factor_base(sflint::FmpzConstRef(bound)));
    assert(context.generator_count() == 2);
    const silex::FactorBase* base = context.factor_base();
    assert(base != nullptr);
    silex::Relation relation(*base);
    silex::Element alpha(field);
    bool skipped = true;

    // (1, 0) from -2: kept.
    assert(alpha.set_si(-2));
    assert(relation.set_generator(alpha));
    assert(Access::append_keep_nonduplicate_relation(skipped, context,
                                                     relation));
    assert(!skipped);
    assert(context.relation_count() == 1);
    assert(context.skipped_dependent_relation_count() == 0);

    // The same relation again: skipped once.
    assert(Access::append_keep_nonduplicate_relation(skipped, context,
                                                     relation));
    assert(skipped);
    assert(context.relation_count() == 1);
    assert(context.skipped_dependent_relation_count() == 1);

    // (-1, 0) from -1/2 differs only in sign: kept, though dependent.
    assert(alpha.set_si_over_si(-1, 2));
    assert(relation.set_generator(alpha));
    sflint::FmpzMat row(1, 2);
    assert(relation.exponents(sflint::FmpzMatRef(row)));
    assert(mat_entry_is_si(row, 0, 0, -1));
    assert(mat_entry_is_si(row, 0, 1, 0));
    skipped = true;
    assert(Access::append_keep_nonduplicate_relation(skipped, context,
                                                     relation));
    assert(!skipped);
    assert(context.relation_count() == 2);
    assert(context.skipped_dependent_relation_count() == 1);

    // Repeating the sign-flipped row is skipped in turn.
    assert(Access::append_keep_nonduplicate_relation(skipped, context,
                                                     relation));
    assert(skipped);
    assert(context.relation_count() == 2);
    assert(context.skipped_dependent_relation_count() == 2);
    return 0;
}

// In the refill phase on a field of degree at most 3, a keep_nonduplicate
// relation whose row is a stored row plus or minus a stored single-prime row
// is skipped only when the quotient of generators is a root of unity; a pair
// whose quotient is the fundamental unit 1 + t is kept, and outside the
// refill phase a torsion pair is kept.  Q(sqrt 2): (t) is the prime above 2
// and 3 + t a prime above 7.
int test_refill_pair_relation_skips_torsion_quotient_only() {
    using Access = silex::detail::ClassGroupRelationSearchAccess;
    silex::NumberField field = quadratic_field(2);
    silex::Order order;
    order = silex::test::equation_order(field);
    silex::ClassGroupContext context(order);
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 7));
    assert(context.build_factor_base(sflint::FmpzConstRef(bound)));
    const silex::FactorBase* base = context.factor_base();
    assert(base != nullptr);

    sflint::FmpzMat coordinates(1, 2);
    silex::OrderElement order_element(order);
    auto element = [&](slong a, slong b) {
        silex::Element out(field);
        sflint::fmpz_set_si(sflint::fmpz_mat_entry(coordinates, 0, 0), a);
        sflint::fmpz_set_si(sflint::fmpz_mat_entry(coordinates, 0, 1), b);
        assert(order_element.set_coordinates(
                sflint::FmpzMatConstRef(coordinates)));
        assert(order_element.get_element(out));
        return out;
    };
    const silex::Element t = element(0, 1);
    const silex::Element prime7 = element(3, 1);
    const silex::Element unit = element(1, 1);
    const silex::Element minus_one = element(-1, 0);
    silex::Element inverse_t(field);
    assert(inverse_t.invert(t));
    silex::Element inverse_prime7(field);
    assert(inverse_prime7.invert(prime7));

    silex::Relation relation(*base);
    bool skipped = true;
    auto append = [&](const silex::Element& alpha) {
        assert(relation.set_generator(alpha));
        assert(Access::append_keep_nonduplicate_relation(skipped, context,
                                                         relation));
    };
    silex::Element alpha(field);
    silex::Element scratch(field);

    // The single-prime rows of t and 3 + t.
    append(t);
    assert(!skipped);
    append(prime7);
    assert(!skipped);
    assert(context.relation_count() == 2);

    // Outside the refill phase, t (3 + t) = row_t + row_7 is kept.
    assert(alpha.multiply(t, prime7));
    append(alpha);
    assert(!skipped);
    assert(context.relation_count() == 3);
    assert(context.skipped_dependent_relation_count() == 0);

    assert(Access::set_refill_relation_phase(context, true));

    // -(3 + t) / t = row_7 - row_t with quotient -1: skipped.
    assert(scratch.multiply(prime7, inverse_t));
    assert(alpha.multiply(scratch, minus_one));
    append(alpha);
    assert(skipped);
    assert(context.relation_count() == 3);
    assert(context.skipped_dependent_relation_count() == 1);

    // (1 + t)(3 + t) / t has the same row, not stored, and quotient 1 + t,
    // a non-torsion unit: kept.
    assert(scratch.multiply(prime7, inverse_t));
    assert(alpha.multiply(scratch, unit));
    append(alpha);
    assert(!skipped);
    assert(context.relation_count() == 4);
    assert(context.skipped_dependent_relation_count() == 1);

    // t / (3 + t) = row_t - row_7 = -(row_7 - row_t), quotient 1: skipped.
    assert(alpha.multiply(t, inverse_prime7));
    append(alpha);
    assert(skipped);
    assert(context.relation_count() == 4);
    assert(context.skipped_dependent_relation_count() == 2);

    // A row that is no stored row plus or minus a single-prime row: kept.
    assert(scratch.multiply(t, t));
    assert(alpha.multiply(scratch, t));
    append(alpha);
    assert(!skipped);
    assert(context.relation_count() == 5);

    // clear() ends the refill phase: on the redefined context the torsion
    // pair -(3 + t) / t is kept.
    context.clear();
    assert(!Access::refill_relation_phase(context));
    assert(context.define(order));
    assert(context.build_factor_base(sflint::FmpzConstRef(bound)));
    base = context.factor_base();
    assert(base != nullptr);
    silex::Relation fresh(*base);
    auto append_fresh = [&](const silex::Element& value) {
        assert(fresh.set_generator(value));
        assert(Access::append_keep_nonduplicate_relation(skipped, context,
                                                         fresh));
    };
    append_fresh(t);
    append_fresh(prime7);
    assert(scratch.multiply(prime7, inverse_t));
    assert(alpha.multiply(scratch, minus_one));
    append_fresh(alpha);
    assert(!skipped);
    assert(context.relation_count() == 3);
    assert(context.skipped_dependent_relation_count() == 0);

    return 0;
}

// Appends, under keep_nonduplicate, the single-prime relations p and r and
// then, in the refill phase, the pair u r / p (row r - row p, quotient u),
// on the maximal order of `field` with the factor base of the primes above
// p <= `bound_value`.  Elements are given by their coefficients in the
// power basis of the field generator t.  Returns whether the pair was
// skipped.
bool refill_pair_skipped(const silex::NumberField& field,
                         slong bound_value,
                         const std::vector<slong>& p_coordinates,
                         const std::vector<slong>& r_coordinates,
                         const std::vector<slong>& u_coordinates) {
    using Access = silex::detail::ClassGroupRelationSearchAccess;
    silex::Order equation = silex::test::equation_order(field);
    silex::Order order(field);
    assert(order.maximal_order(equation));
    silex::ClassGroupContext context(order);
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, bound_value));
    assert(context.build_factor_base(sflint::FmpzConstRef(bound)));
    const silex::FactorBase* base = context.factor_base();
    assert(base != nullptr);

    const slong n = field.degree();
    auto element = [&](const std::vector<slong>& values) {
        assert(static_cast<slong>(values.size()) == n);
        sflint::FmpqPoly polynomial;
        sflint::fmpq_poly_zero(polynomial);
        for (slong j = 0; j < n; ++j) {
            sflint::fmpq_poly_set_coeff_si(
                    polynomial, j, values[static_cast<std::size_t>(j)]);
        }
        silex::Element out(field);
        assert(out.set_fmpq_poly(sflint::FmpqPolyConstRef(polynomial)));
        return out;
    };
    const silex::Element p = element(p_coordinates);
    const silex::Element r = element(r_coordinates);
    const silex::Element u = element(u_coordinates);

    silex::Relation relation(*base);
    bool skipped = true;
    auto append = [&](const silex::Element& alpha) {
        assert(relation.set_generator(alpha));
        assert(Access::append_keep_nonduplicate_relation(skipped, context,
                                                         relation));
    };
    append(p);
    assert(!skipped);
    append(r);
    assert(!skipped);
    assert(context.relation_count() == 2);

    assert(Access::set_refill_relation_phase(context, true));
    silex::Element inverse_p(field);
    assert(inverse_p.invert(p));
    silex::Element scratch(field);
    silex::Element alpha(field);
    assert(scratch.multiply(r, inverse_p));
    assert(alpha.multiply(scratch, u));
    append(alpha);
    assert(context.relation_count() == (skipped ? 2 : 3));
    assert(context.skipped_dependent_relation_count() == (skipped ? 1 : 0));
    return skipped;
}

// The torsion test uses the full order w of the roots of unity.  Q(i)
// (w = 4): 1 + t is the prime above 2 and 2 + t a prime above 5; the pair
// t (2 + t) / (1 + t) has quotient i, of order 4, and is skipped (a test
// with q^2 = 1 would keep it).  Q(sqrt -3) as Q(zeta_3), t^2 + t + 1 = 0
// (w = 6): 1 - t is the prime above 3 and 3 + t a prime above 7
// (N(3 + t) = 9 - 3 + 1); the pair (1 + t)(3 + t) / (1 - t) has quotient
// 1 + t = -t^2, a primitive 6th root of unity, and is skipped (a test with
// q^2 = 1 or q^3 = 1 would keep it).
int test_refill_pair_relation_uses_full_root_of_unity_order() {
    assert(refill_pair_skipped(quadratic_field(-1), 5, {1, 1}, {2, 1},
                               {0, 1}));
    sflint::FmpqPoly polynomial;
    sflint::fmpq_poly_zero(polynomial);
    sflint::fmpq_poly_set_coeff_si(polynomial, 0, 1);
    sflint::fmpq_poly_set_coeff_si(polynomial, 1, 1);
    sflint::fmpq_poly_set_coeff_si(polynomial, 2, 1);
    const silex::NumberField zeta3 = silex::test::field_by_polynomial(
            sflint::FmpqPolyConstRef(polynomial));
    assert(refill_pair_skipped(zeta3, 7, {1, -1}, {3, 1}, {1, 1}));
    return 0;
}

// The skip is limited to fields of degree at most 3.  Q(zeta_8),
// t^4 + 1 = 0: 1 + t is the prime above 2 (N = 2) and 2 + t a prime above
// 17 (N = 2^4 + 1); the pair t (2 + t) / (1 + t) has the torsion quotient
// t and is kept in the refill phase.
int test_refill_pair_relation_kept_above_degree_three() {
    sflint::FmpqPoly polynomial;
    sflint::fmpq_poly_zero(polynomial);
    sflint::fmpq_poly_set_coeff_si(polynomial, 0, 1);
    sflint::fmpq_poly_set_coeff_si(polynomial, 4, 1);
    const silex::NumberField zeta8 = silex::test::field_by_polynomial(
            sflint::FmpqPolyConstRef(polynomial));
    assert(!refill_pair_skipped(zeta8, 17, {1, 1, 0, 0}, {2, 1, 0, 0},
                                {0, 1, 0, 0}));
    return 0;
}

// Under keep_nonduplicate a candidate generating the same ideal as a stored
// generator is skipped before factoring: the skipped-dependent count and the
// associate counter rise by one, no relation is appended, and an armed row
// capture receives the stored row.  A non-associate of equal norm is not
// skipped.  Q(sqrt 2), 7 = (3 + t)(3 - t), 5 + 4t = (1 + t)(3 + t).
int test_generator_associate_precheck_skips_associates() {
    using Access = silex::detail::ClassGroupRelationSearchAccess;
    silex::NumberField field = quadratic_field(2);
    silex::Order order;
    order = silex::test::equation_order(field);
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 10));
    silex::ClassGroupContext context(order);
    assert(context.build_factor_base(sflint::FmpzConstRef(bound)));
    Access::use_route_generator_relation_policy(context);

    sflint::FmpzMat coordinates(1, 2);
    silex::OrderElement order_element(order);
    silex::Element element(field);
    sflint::Fmpq norm;
    auto append = [&](slong a, slong b) {
        sflint::fmpz_set_si(sflint::fmpz_mat_entry(coordinates, 0, 0), a);
        sflint::fmpz_set_si(sflint::fmpz_mat_entry(coordinates, 0, 1), b);
        assert(order_element.set_coordinates(
                sflint::FmpzMatConstRef(coordinates)));
        assert(order_element.get_element(element));
        assert(element.norm(sflint::FmpqRef(norm)));
        bool throttle = false;
        assert(Access::try_append_integral_generator_relation(
                context, throttle, element,
                sflint::FmpzMatConstRef(coordinates),
                sflint::FmpqConstRef(norm), nullptr,
                silex::ClassGroupRelationSource::Search));
        assert(!throttle);
    };

    append(3, 1);
    assert(context.relation_count() == 1);
    assert(context.skipped_dependent_relation_count() == 0);
    assert(Access::generator_associate_skipped_candidates(context) == 0);

    // The associate 5 + 4t is skipped; its row is the stored one.
    sflint::FmpzMat captured(1, context.generator_count());
    Access::arm_generator_relation_row_capture(context, &captured);
    append(5, 4);
    assert(Access::disarm_generator_relation_row_capture(context));
    assert(context.relation_count() == 1);
    assert(context.skipped_dependent_relation_count() == 1);
    assert(Access::generator_associate_skipped_candidates(context) == 1);
    bool contains = false;
    assert(Access::relations_contain_row(
            contains, context, sflint::FmpzMatConstRef(captured)));
    assert(contains);

    // 3 - t has the same norm but generates the other prime above 7.
    append(3, -1);
    assert(context.relation_count() == 2);
    assert(context.skipped_dependent_relation_count() == 1);
    assert(Access::generator_associate_skipped_candidates(context) == 1);

    // Maximal order of Q(sqrt 5), basis (1, phi) with phi = (1 + t)/2, so the
    // multiplication table is not that of a power basis in t.  phi is a
    // non-torsion unit of norm -1 and N(a + b phi) = a^2 + a b - b^2.
    // beta = 3 + phi has norm 11; phi^2 beta = 4 + 5 phi and phi^4 beta =
    // 9 + 14 phi are associates; 4 - phi = conj(beta) has norm 11 but
    // generates the other prime above 11.
    silex::NumberField field5 = quadratic_field(5);
    silex::Order equation5 = silex::test::equation_order(field5);
    silex::Order order5(field5);
    assert(order5.maximal_order(equation5));
    assert(order5.is_maximal());
    sflint::Fmpz bound5;
    assert(set_fmpz_si(bound5, 20));
    silex::ClassGroupContext context5(order5);
    assert(context5.build_factor_base(sflint::FmpzConstRef(bound5)));
    Access::use_route_generator_relation_policy(context5);
    silex::OrderElement element5_order(order5);
    silex::Element element5(field5);
    sflint::Fmpq norm5;
    sflint::FmpzMat coordinates5(1, 2);
    sflint::FmpzMat captured5(1, context5.generator_count());
    auto append5 = [&](slong a, slong b, bool capture) {
        sflint::fmpz_set_si(sflint::fmpz_mat_entry(coordinates5, 0, 0), a);
        sflint::fmpz_set_si(sflint::fmpz_mat_entry(coordinates5, 0, 1), b);
        assert(element5_order.set_coordinates(
                sflint::FmpzMatConstRef(coordinates5)));
        assert(element5_order.get_element(element5));
        assert(element5.norm(sflint::FmpqRef(norm5)));
        if (capture) {
            Access::arm_generator_relation_row_capture(context5, &captured5);
        }
        bool throttle = false;
        assert(Access::try_append_integral_generator_relation(
                context5, throttle, element5,
                sflint::FmpzMatConstRef(coordinates5),
                sflint::FmpqConstRef(norm5), nullptr,
                silex::ClassGroupRelationSource::Search));
        assert(!throttle);
        if (capture) {
            assert(Access::disarm_generator_relation_row_capture(context5));
        }
    };

    // The first append stores beta; its captured row is the reference.
    append5(3, 1, true);
    assert(sflint::fmpq_equal_si(sflint::FmpqConstRef(norm5), 11));
    assert(context5.relation_count() == 1);
    sflint::FmpzMat stored5(1, context5.generator_count());
    sflint::fmpz_mat_set(sflint::FmpzMatRef(stored5),
                         sflint::FmpzMatConstRef(captured5));
    for (slong k = 0; k < 2; ++k) {
        const slong a = k == 0 ? 4 : 9;
        const slong b = k == 0 ? 5 : 14;
        append5(a, b, true);
        assert(context5.relation_count() == 1);
        assert(context5.skipped_dependent_relation_count() == k + 1);
        assert(Access::generator_associate_skipped_candidates(context5) ==
               k + 1);
        assert(sflint::fmpz_mat_equal(sflint::FmpzMatConstRef(captured5),
                                      sflint::FmpzMatConstRef(stored5)));
    }
    append5(4, -1, false);
    assert(context5.relation_count() == 2);
    assert(context5.skipped_dependent_relation_count() == 2);
    assert(Access::generator_associate_skipped_candidates(context5) == 2);

    // Units: after one unit row (phi) is stored, another unit (phi^2 = 1 +
    // phi, norm 1) is skipped, as the duplicate zero row is on the full path.
    append5(0, 1, false);
    assert(context5.relation_count() == 3);
    assert(context5.skipped_dependent_relation_count() == 2);
    append5(1, 1, true);
    assert(context5.relation_count() == 3);
    assert(context5.skipped_dependent_relation_count() == 3);
    assert(Access::generator_associate_skipped_candidates(context5) == 3);
    for (slong j = 0; j < context5.generator_count(); ++j) {
        assert(sflint::fmpz_is_zero(
                sflint::fmpz_mat_entry(captured5, 0, j)));
    }
    return 0;
}

// Above kGeneratorAssociateMaxDegree the associate pre-check is off, so an
// associate of a stored generator reaches the full path and ends at its
// duplicate skip: the skipped-dependent count rises, the associate counter
// does not, and the outcome is the same.  Q(zeta_16), t = zeta_16:
// 1 + t has norm Phi_16(-1) = 2 and t (1 + t) = t + t^2 is an associate.
int test_generator_associate_precheck_off_above_degree_cap() {
    using Access = silex::detail::ClassGroupRelationSearchAccess;
    sflint::FmpqPoly polynomial;
    sflint::fmpq_poly_zero(polynomial);
    sflint::fmpq_poly_set_coeff_si(polynomial, 8, 1);
    sflint::fmpq_poly_set_coeff_si(polynomial, 0, 1);
    silex::NumberField field = silex::test::field_by_polynomial(
            sflint::FmpqPolyConstRef(polynomial));
    silex::Order order;
    order = silex::test::verified_maximal_order(
            silex::test::equation_order(field));
    assert(order.is_equation_order() && order.degree() == 8);
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 40));
    silex::ClassGroupContext context(order);
    assert(context.build_factor_base(sflint::FmpzConstRef(bound)));
    Access::use_route_generator_relation_policy(context);

    sflint::FmpzMat coordinates(1, 8);
    silex::OrderElement order_element(order);
    silex::Element element(field);
    sflint::Fmpq norm;
    auto append = [&](slong c0, slong c1, slong c2) {
        sflint::fmpz_mat_zero(sflint::FmpzMatRef(coordinates));
        sflint::fmpz_set_si(sflint::fmpz_mat_entry(coordinates, 0, 0), c0);
        sflint::fmpz_set_si(sflint::fmpz_mat_entry(coordinates, 0, 1), c1);
        sflint::fmpz_set_si(sflint::fmpz_mat_entry(coordinates, 0, 2), c2);
        assert(order_element.set_coordinates(
                sflint::FmpzMatConstRef(coordinates)));
        assert(order_element.get_element(element));
        assert(element.norm(sflint::FmpqRef(norm)));
        assert(sflint::fmpq_equal_si(sflint::FmpqConstRef(norm), 2));
        bool throttle = false;
        assert(Access::try_append_integral_generator_relation(
                context, throttle, element,
                sflint::FmpzMatConstRef(coordinates),
                sflint::FmpqConstRef(norm), nullptr,
                silex::ClassGroupRelationSource::Search));
        assert(!throttle);
    };

    append(1, 1, 0);
    assert(context.relation_count() == 1);
    assert(context.skipped_dependent_relation_count() == 0);
    append(0, 1, 1);
    assert(context.relation_count() == 1);
    assert(context.skipped_dependent_relation_count() == 1);
    assert(Access::generator_associate_skipped_candidates(context) == 0);
    return 0;
}

// The small-LLL torsion-orbit skip passes over a candidate only when its
// full test would count it and then skip its exponent row as an exact
// repeat of a stored row (keep_nonduplicate).  Over Q(zeta_16) the reduced
// unit-ideal basis yields many root-of-unity multiples of earlier smooth
// candidates; the loop with the skip must leave every count, flag and
// stored relation exactly as the loop without it.
int test_small_lll_torsion_orbit_skip_keeps_counters() {
    namespace rs = silex::detail::relation_search;
    using Access = silex::detail::ClassGroupRelationSearchAccess;
    sflint::FmpqPoly polynomial;
    sflint::fmpq_poly_zero(polynomial);
    sflint::fmpq_poly_set_coeff_si(polynomial, 8, 1);
    sflint::fmpq_poly_set_coeff_si(polynomial, 0, 1);
    silex::NumberField field = silex::test::field_by_polynomial(
            sflint::FmpqPolyConstRef(polynomial));
    silex::Order order;
    order = silex::test::verified_maximal_order(
            silex::test::equation_order(field));
    assert(order.is_equation_order());
    silex::Ideal unit_ideal(order);
    assert(unit_ideal.is_defined() && unit_ideal.one());
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 40));
    silex::detail::ClassGroupRelationOptions options;

    struct Outcome {
        slong tried = 0;
        slong accepted = 0;
        bool goal = false;
        bool throttle = false;
        slong rejected = 0;
    };
    auto run = [&](silex::ClassGroupContext& context,
                   rs::SmallLllTorsionOrbit* torsion_orbit,
                   const silex::detail::ClassGroupRelationOptions& run_options) {
        Outcome out;
        assert(context.build_factor_base(sflint::FmpzConstRef(bound)));
        Access::use_route_generator_relation_policy(context);
        rs::NormPrefilter prefilter;
        assert(rs::build_norm_prefilter(prefilter, *context.factor_base(),
                                        sflint::FmpzConstRef(bound), false));
        if (torsion_orbit != nullptr) {
            rs::build_small_lll_torsion_orbit(*torsion_orbit, order,
                                              &prefilter);
            assert(torsion_orbit->active);
            assert(torsion_orbit->torsion_order == 16);
        }
        out.accepted = context.relation_count();
        assert(rs::collect_order_small_lll_relations(
                context, order, unit_ideal, &prefilter, WORD_MAX, run_options,
                out.tried, out.accepted, out.goal, out.throttle,
                silex::ClassGroupRelationSource::Search, WORD(-1), nullptr,
                torsion_orbit));
        out.rejected = prefilter.rejected_count;
        return out;
    };

    auto compare = [&](const silex::detail::ClassGroupRelationOptions& opts,
                       slong& tried_out, slong& skipped_out) {
        silex::ClassGroupContext full(order);
        silex::ClassGroupContext skipping(order);
        rs::SmallLllTorsionOrbit orbit;
        const Outcome a = run(full, nullptr, opts);
        const Outcome b = run(skipping, &orbit, opts);
        assert(a.tried == b.tried);
        assert(a.accepted == b.accepted);
        assert(a.goal == b.goal);
        assert(a.throttle == b.throttle);
        assert(a.rejected == b.rejected);
        assert(full.skipped_dependent_relation_count() ==
               skipping.skipped_dependent_relation_count());
        assert(skipping.skipped_dependent_relation_count() >=
               orbit.skipped_candidates);
        assert(full.relation_count() == skipping.relation_count());
        const silex::RelationMatrix& full_rows = Access::relations(full);
        const silex::RelationMatrix& skipping_rows =
                Access::relations(skipping);
        sflint::FmpzMat row(1, full.generator_count());
        for (slong i = 0; i < full.relation_count(); ++i) {
            assert(full_rows.row(sflint::FmpzMatRef(row), i));
            assert(skipping_rows.row_equal(sflint::FmpzMatConstRef(row), i));
            const silex::Element* left = full_rows.generator_at(i);
            const silex::Element* right = skipping_rows.generator_at(i);
            assert(left != nullptr && right != nullptr && left->equal(*right));
        }
        tried_out = a.tried;
        skipped_out = orbit.skipped_candidates;
    };

    slong full_tried = 0;
    slong full_skipped = 0;
    compare(options, full_tried, full_skipped);
    assert(full_skipped > 0);

    // A finite candidate budget that runs out partway through the orbit
    // skips: the skip stops with the full test at the same candidate.
    silex::detail::ClassGroupRelationOptions limited = options;
    limited.max_candidates = full_tried - full_skipped / 2;
    assert(limited.max_candidates > 0 && limited.max_candidates < full_tried);
    slong limited_tried = 0;
    slong limited_skipped = 0;
    compare(limited, limited_tried, limited_skipped);
    assert(limited_tried == limited.max_candidates);
    assert(limited_skipped > 0 && limited_skipped < full_skipped);

    // A field with a real place has only +-1: the orbit stays off.
    silex::NumberField real_field = cubic_field(-3, 1);
    silex::Order real_order;
    real_order = silex::test::equation_order(real_field);
    rs::SmallLllTorsionOrbit real_orbit;
    rs::build_small_lll_torsion_orbit(real_orbit, real_order, nullptr);
    assert(!real_orbit.active);

    // Even degree, yet still off: a real quadratic (has real places) and
    // Q(sqrt(-5)) (totally complex, only +-1).
    silex::NumberField real_quadratic = quadratic_field(2);
    silex::Order real_quadratic_order;
    real_quadratic_order = silex::test::equation_order(real_quadratic);
    rs::SmallLllTorsionOrbit real_quadratic_orbit;
    rs::build_small_lll_torsion_orbit(real_quadratic_orbit,
                                      real_quadratic_order, nullptr);
    assert(!real_quadratic_orbit.active);
    silex::NumberField imaginary_quadratic = quadratic_field(-5);
    silex::Order imaginary_quadratic_order;
    imaginary_quadratic_order =
            silex::test::equation_order(imaginary_quadratic);
    rs::SmallLllTorsionOrbit imaginary_quadratic_orbit;
    rs::build_small_lll_torsion_orbit(imaginary_quadratic_orbit,
                                      imaginary_quadratic_order, nullptr);
    assert(!imaginary_quadratic_orbit.active);
    return 0;
}

// The order-basis coordinate norm on an order that is not the equation
// order (the maximal order of x^3 - 12 x^2 - 15 x - 1, index 27) gives the
// small-LLL loop the norms and elements the Element::norm path gives: the
// same candidates are tried, screened and stored, with equal rows and
// generators.
int test_small_lll_order_basis_norm_keeps_relations() {
    namespace rs = silex::detail::relation_search;
    using Access = silex::detail::ClassGroupRelationSearchAccess;
    sflint::FmpqPoly polynomial;
    sflint::fmpq_poly_zero(polynomial);
    sflint::fmpq_poly_set_coeff_si(polynomial, 3, 1);
    sflint::fmpq_poly_set_coeff_si(polynomial, 2, -12);
    sflint::fmpq_poly_set_coeff_si(polynomial, 1, -15);
    sflint::fmpq_poly_set_coeff_si(polynomial, 0, -1);
    silex::NumberField field = silex::test::field_by_polynomial(
            sflint::FmpqPolyConstRef(polynomial));
    silex::Order order(field);
    assert(order.maximal_order(silex::test::equation_order(field)));
    assert(!order.is_equation_order());
    // The unit ideal gives smooth candidates and duplicates, the principal
    // ideal (2 + w_1) candidates whose norms leave the factor base.
    silex::OrderElement generator(order);
    sflint::FmpzMat generator_coordinates(1, 3);
    fmpz_set_si(fmpz_mat_entry(generator_coordinates.raw(), 0, 0), 2);
    fmpz_set_si(fmpz_mat_entry(generator_coordinates.raw(), 0, 1), 1);
    assert(generator.set_coordinates(
            sflint::FmpzMatConstRef(generator_coordinates)));
    silex::Ideal principal_ideal(order);
    assert(principal_ideal.is_defined() &&
           principal_ideal.set_principal(generator));
    silex::Ideal unit_ideal(order);
    assert(unit_ideal.is_defined() && unit_ideal.one());
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 30));
    silex::detail::ClassGroupRelationOptions options;

    struct Outcome {
        slong tried = 0;
        slong accepted = 0;
        bool goal = false;
        bool throttle = false;
        slong rejected = 0;
    };
    auto run = [&](silex::ClassGroupContext& context, bool order_basis_norm) {
        Outcome out;
        assert(context.build_factor_base(sflint::FmpzConstRef(bound)));
        Access::use_route_generator_relation_policy(context);
        rs::NormPrefilter prefilter;
        assert(rs::build_norm_prefilter(prefilter, *context.factor_base(),
                                        sflint::FmpzConstRef(bound), false));
        assert(!prefilter.has_equation_order_norm_polynomial);
        assert(prefilter.has_order_basis_norm_polynomial);
        prefilter.has_order_basis_norm_polynomial = order_basis_norm;
        out.accepted = context.relation_count();
        for (const silex::Ideal* ideal : {&unit_ideal, &principal_ideal}) {
            assert(rs::collect_order_small_lll_relations(
                    context, order, *ideal, &prefilter, WORD_MAX, options,
                    out.tried, out.accepted, out.goal, out.throttle,
                    silex::ClassGroupRelationSource::Search, WORD(-1),
                    nullptr, nullptr));
        }
        out.rejected = prefilter.rejected_count;
        return out;
    };

    silex::ClassGroupContext element_norm(order);
    silex::ClassGroupContext order_basis_norm(order);
    const Outcome a = run(element_norm, false);
    const Outcome b = run(order_basis_norm, true);
    assert(a.tried > 0 && a.rejected > 0);
    assert(a.tried == b.tried);
    assert(a.accepted == b.accepted);
    assert(a.goal == b.goal);
    assert(a.throttle == b.throttle);
    assert(a.rejected == b.rejected);
    assert(element_norm.skipped_dependent_relation_count() ==
           order_basis_norm.skipped_dependent_relation_count());
    assert(element_norm.relation_count() > 0);
    assert(element_norm.skipped_dependent_relation_count() > 0);
    assert(element_norm.relation_count() == order_basis_norm.relation_count());
    const silex::RelationMatrix& left_rows = Access::relations(element_norm);
    const silex::RelationMatrix& right_rows =
            Access::relations(order_basis_norm);
    sflint::FmpzMat row(1, element_norm.generator_count());
    for (slong i = 0; i < element_norm.relation_count(); ++i) {
        assert(left_rows.row(sflint::FmpzMatRef(row), i));
        assert(right_rows.row_equal(sflint::FmpzMatConstRef(row), i));
        const silex::Element* left = left_rows.generator_at(i);
        const silex::Element* right = right_rows.generator_at(i);
        assert(left != nullptr && right != nullptr && left->equal(*right));
    }
    return 0;
}

// build_norm_prefilter turns the order-basis coordinate norm on only for an
// order that is neither the equation order nor on the Arb coordinate route.
int test_build_norm_prefilter_order_basis_flag() {
    namespace rs = silex::detail::relation_search;
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 30));
    auto field_of = [](const slong* coefficients, slong length) {
        sflint::FmpqPoly polynomial;
        sflint::fmpq_poly_zero(polynomial);
        for (slong i = 0; i < length; ++i) {
            sflint::fmpq_poly_set_coeff_si(polynomial, i, coefficients[i]);
        }
        return silex::test::field_by_polynomial(
                sflint::FmpqPolyConstRef(polynomial));
    };
    auto build = [&](const silex::Order& order, rs::NormPrefilter& prefilter) {
        silex::ClassGroupContext context(order);
        assert(context.build_factor_base(sflint::FmpzConstRef(bound)));
        assert(rs::build_norm_prefilter(prefilter, *context.factor_base(),
                                        sflint::FmpzConstRef(bound), false));
    };
    constexpr slong cubic[] = {-1, -15, -12, 1};
    const silex::NumberField cubic_field = field_of(cubic, 4);
    {
        // The equation order uses the field polynomial instead.
        constexpr slong pure[] = {-2, 0, 0, 1};
        const silex::NumberField pure_field = field_of(pure, 4);
        const silex::Order order = silex::test::verified_maximal_order(
                silex::test::equation_order(pure_field));
        assert(order.is_equation_order());
        rs::NormPrefilter prefilter;
        build(order, prefilter);
        assert(prefilter.has_equation_order_norm_polynomial);
        assert(!prefilter.has_order_basis_norm_polynomial);
    }
    {
        silex::Order order(cubic_field);
        assert(order.maximal_order(silex::test::equation_order(cubic_field)));
        rs::NormPrefilter prefilter;
        build(order, prefilter);
        assert(!prefilter.use_arb_coordinate_norm);
        assert(prefilter.has_order_basis_norm_polynomial);
    }
    {
        // x^8 - 1280 (degree 8, 11-bit coefficient, root 2 * 5^(1/8)): the
        // maximal order is not the equation order and the Arb route is
        // preferred, so the order-basis norm stays off.
        constexpr slong arb[] = {-1280, 0, 0, 0, 0, 0, 0, 0, 1};
        const silex::NumberField field = field_of(arb, 9);
        silex::Order order(field);
        assert(order.maximal_order(silex::test::equation_order(field)));
        assert(!order.is_equation_order());
        rs::NormPrefilter prefilter;
        build(order, prefilter);
        assert(prefilter.use_arb_coordinate_norm);
        assert(!prefilter.has_order_basis_norm_polynomial);
    }
    return 0;
}

// Counts failed debug checks and runs of the publish_presentation
// relation-lattice check (an expensive check logs its label before it runs).
struct PublishLatticeCheckCounts {
    slong failures = 0;
    slong runs = 0;
};

#if defined(SILEX_ENABLE_DEBUG_CHECKS) && SILEX_ENABLE_DEBUG_CHECKS
void count_publish_lattice_check_failure(void* user,
                                         silex::DiagnosticsModule,
                                         silex::DebugLevel,
                                         const char*,
                                         const char*,
                                         int,
                                         const char*,
                                         const char*) noexcept {
    ++static_cast<PublishLatticeCheckCounts*>(user)->failures;
}

void count_publish_lattice_check_run(void* user,
                                     silex::DiagnosticsModule,
                                     silex::LogLevel,
                                     const char*,
                                     const char* message,
                                     const char* detail) noexcept {
    if (message != nullptr && detail != nullptr &&
        std::strcmp(message, "running expensive debug check") == 0 &&
        std::strcmp(detail,
                    "published relation rows lie in the row-module "
                    "lattice") == 0) {
        ++static_cast<PublishLatticeCheckCounts*>(user)->runs;
    }
}
#endif

// The published invariants equal those of an independent
// FiniteAbelianGroup::set_relation_matrix on the stored relations.
bool published_invariants_match_relations(
        const silex::ClassGroupContext& context) noexcept {
    const std::optional<sflint::FmpzMat> rows = context.relations();
    silex::FiniteAbelianGroup independent;
    if (!rows.has_value() ||
        !independent.set_relation_matrix(sflint::FmpzMatConstRef(*rows)) ||
        independent.invariant_count() != context.invariant_count()) {
        return false;
    }
    for (slong i = 0; i < context.invariant_count(); ++i) {
        const std::optional<sflint::Fmpz> published = context.invariant(i);
        const std::optional<sflint::Fmpz> expected = independent.invariant(i);
        if (!published.has_value() || !expected.has_value() ||
            fmpz_equal(published->raw(), expected->raw()) == 0) {
            return false;
        }
    }
    return true;
}

// Invariant (I) of the publish_presentation relation-lattice audit: after a
// mixed sequence of native appends (kept, exact rejections and duplicate
// skips), keep appends (a module-duplicate witness and a dependent row) and
// keep_nonduplicate appends (a skipped repeat and a kept dependent row),
// publish_presentation publishes the invariants of the stored relations.
// Under SILEX_ENABLE_DEBUG_CHECKS the expensive publish check runs on every
// publish and does not fail.
int test_publish_matches_relation_lattice_after_mixed_appends() {
    using Access = silex::detail::ClassGroupRelationSearchAccess;
    silex::NumberField field = degree_one_field();
    silex::Order order;
    order = silex::test::equation_order(field);
    silex::ClassGroupContext context(order);
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 5));
    assert(context.build_factor_base(sflint::FmpzConstRef(bound)));
    assert(context.generator_count() == 3);

    PublishLatticeCheckCounts counts;
    silex::DiagnosticsContext diagnostics;
    silex::diagnostics_context_init(diagnostics);
#if defined(SILEX_ENABLE_DEBUG_CHECKS) && SILEX_ENABLE_DEBUG_CHECKS
    const silex::DiagnosticsModuleMask class_group_mask =
            silex::diagnostics_module_bit(
                    silex::DiagnosticsModule::class_group);
    silex::diagnostics_set_debug_checks(
            diagnostics, silex::DebugLevel::expensive, class_group_mask,
            count_publish_lattice_check_failure, &counts);
    silex::diagnostics_set_logging(diagnostics, silex::LogLevel::detail,
                                   class_group_mask,
                                   count_publish_lattice_check_run, &counts);
#endif
    context.set_diagnostics(&diagnostics);

    const silex::FactorBase* base = context.factor_base();
    assert(base != nullptr);
    silex::Relation relation(*base);
    silex::Element alpha(field);
    bool skipped = true;
    // Exponent rows over the primes (2, 3, 5).
    const auto set_relation = [&](slong numerator, slong denominator) {
        assert(alpha.set_si_over_si(numerator, denominator));
        assert(relation.set_generator(alpha));
    };

    // Native appends before any presentation take the exact decision.
    set_relation(12, 1);  // (2, 1, 0): rank
    assert(context.append_relation(relation));
    set_relation(18, 1);  // (1, 2, 0): rank
    assert(context.append_relation(relation));
    assert(context.relation_count() == 2);
    set_relation(216, 1);  // (3, 3, 0), in the lattice: rejected
    assert(context.append_relation(relation));
    set_relation(12, 1);  // stored row again: duplicate, skipped
    assert(context.append_relation(relation));
    set_relation(2, 3);  // (1, -1, 0), in the lattice: rejected
    assert(context.append_relation(relation));
    assert(context.relation_count() == 2);
    assert(context.skipped_dependent_relation_count() == 3);
    set_relation(25, 1);  // (0, 0, 2): rank
    assert(context.append_relation(relation));
    assert(context.relation_count() == 3);
    assert(context.relation_rank() == 3);

    // Z^3 / <(2,1,0), (1,2,0), (0,0,2)> = Z/6.
    assert(context.publish_presentation());
    assert(counts.failures == 0);
    assert(published_invariants_match_relations(context));
    assert(context.invariant_count() == 1);
    assert(context.order().has_value() &&
           sflint::fmpz_equal_si(*context.order(), 6));

    // keep: a module duplicate kept as a witness, then a dependent row.
    set_relation(12, 1);
    assert(Access::append_search_relation(skipped, context, relation));
    assert(!skipped);
    set_relation(216, 1);
    assert(Access::append_search_relation(skipped, context, relation));
    assert(!skipped);
    assert(context.relation_count() == 5);

    // keep_nonduplicate: a stored row is skipped, a new dependent row kept.
    set_relation(18, 1);
    assert(Access::append_keep_nonduplicate_relation(skipped, context,
                                                     relation));
    assert(skipped);
    set_relation(2, 3);
    assert(Access::append_keep_nonduplicate_relation(skipped, context,
                                                     relation));
    assert(!skipped);
    assert(context.relation_count() == 6);
    assert(context.skipped_dependent_relation_count() == 4);
    assert(!context.has_presentation());

    // Native again: an in-lattice row is rejected after the keep appends
    // left the row-module checkpoint unsynced, then (0, 0, 1) refines the
    // index and is kept.
    set_relation(144, 1);  // (4, 2, 0)
    assert(context.append_relation(relation));
    assert(context.relation_count() == 6);
    assert(context.skipped_dependent_relation_count() == 5);
    set_relation(5, 1);
    assert(context.append_relation(relation));
    assert(context.relation_count() == 7);

    // Z^3 / <(2,1,0), (1,2,0), (0,0,1)> = Z/3.
    assert(context.publish_presentation());
    assert(counts.failures == 0);
    assert(published_invariants_match_relations(context));
    assert(context.invariant_count() == 1);
    assert(context.order().has_value() &&
           sflint::fmpz_equal_si(*context.order(), 3));

    context.set_diagnostics(nullptr);
#if defined(SILEX_ENABLE_DEBUG_CHECKS) && SILEX_ENABLE_DEBUG_CHECKS
    assert(counts.runs == 2);
#else
    assert(counts.runs == 0);
#endif
    return 0;
}

// The published presentation equals an independent
// FiniteAbelianGroup::set_relation_matrix on the stored relations: same
// relation rows, invariants, generators, reduction, and relation-kernel and
// invariant-generator witnesses (the last two depend on the rows).
bool published_presentation_matches_relations(
        const silex::ClassGroupContext& context) noexcept {
    const std::optional<sflint::FmpzMat> rows = context.relations();
    silex::FiniteAbelianGroup independent;
    silex::FiniteAbelianGroup published;
    if (!rows.has_value() ||
        !independent.set_relation_matrix(sflint::FmpzMatConstRef(*rows)) ||
        !context.presentation(published) ||
        !published_invariants_match_relations(context)) {
        return false;
    }
    const slong m = independent.relation_count();
    const slong n = independent.generator_count();
    const slong k = independent.invariant_count();
    const slong kernels = independent.relation_kernel_count();
    if (published.relation_count() != m ||
        published.generator_count() != n ||
        published.invariant_count() != k ||
        published.relation_kernel_count() != kernels) {
        return false;
    }
    sflint::FmpzMat published_rows(m, n);
    sflint::FmpzMat published_generators(k, n);
    sflint::FmpzMat independent_generators(k, n);
    sflint::FmpzMat published_kernel(kernels, m);
    sflint::FmpzMat independent_kernel(kernels, m);
    sflint::FmpzMat published_combinations(k, m);
    sflint::FmpzMat independent_combinations(k, m);
    sflint::FmpzMat published_row(1, n);
    sflint::FmpzMat independent_row(1, n);
    for (slong j = 0; j < n; ++j) {
        sflint::fmpz_set_si(sflint::fmpz_mat_entry(published_row, 0, j),
                            7 * j + 5);
        sflint::fmpz_set_si(sflint::fmpz_mat_entry(independent_row, 0, j),
                            7 * j + 5);
    }
    return published.relations(sflint::FmpzMatRef(published_rows)) &&
           sflint::fmpz_mat_equal(published_rows, *rows) &&
           published.invariant_generator_matrix(
                   sflint::FmpzMatRef(published_generators)) &&
           independent.invariant_generator_matrix(
                   sflint::FmpzMatRef(independent_generators)) &&
           sflint::fmpz_mat_equal(published_generators,
                                  independent_generators) &&
           published.relation_kernel_matrix(
                   sflint::FmpzMatRef(published_kernel)) &&
           independent.relation_kernel_matrix(
                   sflint::FmpzMatRef(independent_kernel)) &&
           sflint::fmpz_mat_equal(published_kernel, independent_kernel) &&
           published.invariant_generator_relation_matrix(
                   sflint::FmpzMatRef(published_combinations)) &&
           independent.invariant_generator_relation_matrix(
                   sflint::FmpzMatRef(independent_combinations)) &&
           sflint::fmpz_mat_equal(published_combinations,
                                  independent_combinations) &&
           published.reduce(sflint::FmpzMatRef(published_row)) &&
           independent.reduce(sflint::FmpzMatRef(independent_row)) &&
           sflint::fmpz_mat_equal(published_row, independent_row);
}

#if defined(SILEX_ENABLE_PROFILING) && SILEX_ENABLE_PROFILING
void count_smith_form_reused(void* user,
                             silex::DiagnosticsModule,
                             silex::ProfileEvent event,
                             const char*,
                             const char* label) noexcept {
    if (event == silex::ProfileEvent::event && label != nullptr &&
        std::strcmp(label,
                    "class_group.publish_presentation.smith_form_reused") ==
                0) {
        ++*static_cast<long*>(user);
    }
}
#endif

// A relation append retires the published presentation, and the next
// publish_presentation republishes into its storage; with an unchanged HNF
// basis only the relation rows are replaced.  After each further relation
// the published presentation, whose relation-kernel and invariant-generator
// witnesses were filled before the append, equals one computed afresh from
// the stored relations, and every relation-kernel witness is a unit.
int test_republish_with_unchanged_basis_matches_fresh_presentation() {
    using Access = silex::detail::ClassGroupRelationSearchAccess;
    silex::NumberField field = degree_one_field();
    silex::Order order;
    order = silex::test::equation_order(field);
    silex::ClassGroupContext context(order);
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 5));
    assert(context.build_factor_base(sflint::FmpzConstRef(bound)));
    assert(context.generator_count() == 3);

    long reused = 0;
    silex::DiagnosticsContext diagnostics;
    silex::diagnostics_context_init(diagnostics);
#if defined(SILEX_ENABLE_PROFILING) && SILEX_ENABLE_PROFILING
    silex::diagnostics_set_profiling(
            diagnostics, true,
            silex::diagnostics_module_bit(
                    silex::DiagnosticsModule::class_group),
            count_smith_form_reused, &reused);
#endif
    context.set_diagnostics(&diagnostics);

    const silex::FactorBase* base = context.factor_base();
    assert(base != nullptr);
    silex::Relation relation(*base);
    silex::Element alpha(field);
    bool skipped = true;
    // Exponent rows over the primes (2, 3, 5).
    const auto set_relation = [&](slong numerator, slong denominator) {
        assert(alpha.set_si_over_si(numerator, denominator));
        assert(relation.set_generator(alpha));
    };
    silex::FactoredElement witness(field);
    silex::Element value(field);
    silex::FractionalIdeal ideal(order);
    sflint::FmpzMat row(1, 3);
    // Fills the lazily computed witnesses of the published presentation and
    // checks that every relation-kernel witness is a unit.
    const auto use_witnesses = [&]() {
        const slong kernels = context.relation_kernel_unit_count();
        for (slong i = 0; i < kernels; ++i) {
            assert(context.relation_kernel_unit(witness, i));
            assert(witness.evaluate(value));
            assert(ideal.set_principal(value));
            assert(silex::ideal_factor_over_base(sflint::FmpzMatRef(row),
                                                 ideal, *base));
            for (slong j = 0; j < 3; ++j) {
                assert(mat_entry_is_si(row, 0, j, 0));
            }
        }
        assert(!context.relation_kernel_unit(witness, kernels));
        for (slong i = 0; i < context.invariant_count(); ++i) {
            assert(context.invariant_generator_power_witness(witness, i));
        }
    };

    set_relation(12, 1);  // (2, 1, 0)
    assert(context.append_relation(relation));
    set_relation(18, 1);  // (1, 2, 0)
    assert(context.append_relation(relation));
    set_relation(25, 1);  // (0, 0, 2)
    assert(context.append_relation(relation));
    assert(context.relation_count() == 3);
    // Z^3 / <(2,1,0), (1,2,0), (0,0,2)> = Z/6.
    assert(context.publish_presentation());
    assert(published_presentation_matches_relations(context));
    use_witnesses();
    assert(reused == 0);

    // Two rows in the lattice, kept: the basis is unchanged, and each
    // publish replaces only the relation rows of the retired presentation.
    set_relation(216, 1);  // (3, 3, 0)
    assert(Access::append_search_relation(skipped, context, relation));
    assert(!skipped && !context.has_presentation());
    assert(context.publish_presentation());
    assert(context.relation_count() == 4);
    assert(context.relation_kernel_unit_count() == 1);
    assert(published_presentation_matches_relations(context));
    use_witnesses();
    set_relation(2, 3);  // (1, -1, 0)
    assert(Access::append_search_relation(skipped, context, relation));
    assert(!skipped && !context.has_presentation());
    assert(context.publish_presentation());
    assert(context.relation_count() == 5);
    assert(context.relation_kernel_unit_count() == 2);
    assert(published_presentation_matches_relations(context));
    use_witnesses();
    // Publishing again without an append keeps the presentation.
    assert(context.publish_presentation());
    assert(published_presentation_matches_relations(context));
    use_witnesses();

    // (0, 0, 1) refines the lattice: the Smith form is recomputed.
    set_relation(5, 1);
    assert(context.append_relation(relation));
    assert(context.relation_count() == 6);
    assert(context.publish_presentation());
    assert(published_presentation_matches_relations(context));
    use_witnesses();
    // Z^3 / <(2,1,0), (1,2,0), (0,0,1)> = Z/3.
    assert(context.order().has_value() &&
           sflint::fmpz_equal_si(*context.order(), 3));

    context.set_diagnostics(nullptr);
#if defined(SILEX_ENABLE_PROFILING) && SILEX_ENABLE_PROFILING
    assert(reused == 3);
#else
    assert(reused == 0);
#endif
    return 0;
}

int test_set_relation_matrix_preserves_on_failure() {
    silex::NumberField field = degree_one_field();
    silex::Order order;
    order = silex::test::equation_order(field);

    silex::FactorBase base2(order);
    silex::FactorBase base3(order);
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 2));
    assert(base2.build(sflint::FmpzConstRef(bound)));
    assert(set_fmpz_si(bound, 3));
    assert(base3.build(sflint::FmpzConstRef(bound)));

    silex::Element alpha(field);
    silex::Relation relation2(base2);
    silex::RelationMatrix matrix2(base2);
    assert(alpha.set_si(4));
    assert(relation2.set_generator(alpha));
    assert(matrix2.append(relation2));

    silex::ClassGroupContext context(order);
    sflint::Fmpz order_out;
    assert(context.set_relation_matrix(matrix2));
    assert(context.has_presentation());
    assert(context.generator_count() == 1);
    assert(context.relation_count() == 1);
    assert(context.factor_base_generation_status() ==
           silex::ProofState::not_checked);
    assert(!context.factor_base_build_bound(sflint::FmpzRef(order_out)));
    assert(!context.factor_base_generation_bound(sflint::FmpzRef(order_out)));
    assert(!context.factor_base_generation_checked_bound(
            sflint::FmpzRef(order_out)));
    assert(context.factor_base_generation_record_count() == 0);
    assert(context.relation_source_count(
                   silex::ClassGroupRelationSource::Supplied) == 1);

    silex::ClassGroupRelationSource source =
            silex::ClassGroupRelationSource::Unknown;
    assert(context.relation_source(source, 0));
    assert(source == silex::ClassGroupRelationSource::Supplied);

    assert(context.order(sflint::FmpzRef(order_out)));
    assert(sflint::fmpz_equal_si(order_out, 2));

    silex::Relation relation3(base3);
    silex::RelationMatrix rank_deficient(base3);
    assert(alpha.set_si(2));
    assert(relation3.set_generator(alpha));
    assert(rank_deficient.append(relation3));
    assert(!context.set_relation_matrix(rank_deficient));

    assert(context.has_presentation());
    assert(context.generator_count() == 1);
    assert(context.relation_count() == 1);
    assert(context.order(sflint::FmpzRef(order_out)));
    assert(sflint::fmpz_equal_si(order_out, 2));

    sflint::FmpzMat rows(1, 1);
    assert(context.relations(sflint::FmpzMatRef(rows)));
    assert(mat_entry_is_si(rows, 0, 0, 2));

    silex::NumberField other_field = degree_one_field();
    silex::Order other_order;
    other_order = silex::test::equation_order(other_field);
    silex::FactorBase other_base(other_order);
    assert(set_fmpz_si(bound, 2));
    assert(other_base.build(sflint::FmpzConstRef(bound)));
    silex::Relation other_relation(other_base);
    silex::RelationMatrix other_matrix(other_base);
    silex::Element other_alpha(other_field);
    assert(other_alpha.set_si(4));
    assert(other_relation.set_generator(other_alpha));
    assert(other_matrix.append(other_relation));
    assert(!context.set_relation_matrix(other_matrix));
    assert(context.order(sflint::FmpzRef(order_out)));
    assert(sflint::fmpz_equal_si(order_out, 2));

    return 0;
}

int test_relation_kernel_unit_witness() {
    silex::NumberField field = degree_one_field();
    silex::Order order;
    order = silex::test::equation_order(field);

    silex::ClassGroupContext context(order);
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 2));
    assert(context.build_factor_base(sflint::FmpzConstRef(bound)));

    const silex::FactorBase* base = context.factor_base();
    assert(base != nullptr);
    silex::Relation relation(*base);
    silex::Element alpha(field);
    assert(alpha.set_si(4));
    assert(relation.set_generator(alpha));
    assert(context.append_relation(relation));
    assert(alpha.set_si(2));
    assert(relation.set_generator(alpha));
    assert(context.append_relation(relation));
    assert(context.publish_presentation());

    assert(context.invariant_count() == 0);
    assert(context.relation_count() == 2);
    assert(context.generator_count() == 1);
    assert(context.relation_kernel_unit_count() == 1);

    silex::FactoredElement unit_witness(field);
    silex::Element unit_value(field);
    silex::FractionalIdeal unit_ideal(order);
    sflint::FmpzMat row(1, 1);
    assert(context.relation_kernel_unit(unit_witness, 0));
    assert(unit_witness.evaluate(unit_value));
    assert(unit_ideal.set_principal(unit_value));
    assert(silex::ideal_factor_over_base(sflint::FmpzMatRef(row),
                                         unit_ideal, *base));
    assert(mat_entry_is_si(row, 0, 0, 0));
    assert(!context.relation_kernel_unit(unit_witness, -1));
    assert(!context.relation_kernel_unit(unit_witness, 1));
    assert(!context.invariant_generator_power_witness(unit_witness, 0));

    return 0;
}

// relation_kernel_unit reads a reduced kernel cached with the presentation;
// appending a relation and publishing again must rebuild it, so every
// index of the new kernel yields a unit witness.
int test_relation_kernel_unit_follows_republished_presentation() {
    silex::NumberField field = degree_one_field();
    silex::Order order;
    order = silex::test::equation_order(field);

    silex::ClassGroupContext context(order);
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 2));
    assert(context.build_factor_base(sflint::FmpzConstRef(bound)));

    const silex::FactorBase* base = context.factor_base();
    assert(base != nullptr);
    silex::Relation relation(*base);
    silex::Element alpha(field);
    // Exponent rows 8, 4, 2, 1: each strictly enlarges the relation
    // lattice, so the native policy keeps every one.
    const slong generators[] = {256, 16, 4, 2};
    silex::FactoredElement unit_witness(field);
    silex::Element unit_value(field);
    silex::FractionalIdeal unit_ideal(order);
    sflint::FmpzMat row(1, 1);
    for (slong count = 1; count <= 4; ++count) {
        assert(alpha.set_si(generators[count - 1]));
        assert(relation.set_generator(alpha));
        assert(context.append_relation(relation));
        assert(context.publish_presentation());
        assert(context.relation_count() == count);
        assert(context.relation_kernel_unit_count() == count - 1);
        for (slong i = 0; i < count - 1; ++i) {
            assert(context.relation_kernel_unit(unit_witness, i));
            assert(unit_witness.evaluate(unit_value));
            assert(unit_ideal.set_principal(unit_value));
            assert(silex::ideal_factor_over_base(sflint::FmpzMatRef(row),
                                                 unit_ideal, *base));
            assert(mat_entry_is_si(row, 0, 0, 0));
        }
        assert(!context.relation_kernel_unit(unit_witness, count - 1));
    }
    return 0;
}

// An exponent outside slong is never expanded for a base that is not a
// root of unity: x^e would have height |e| h(x) > 2^63 h(x).  The power
// fails closed and leaves the accumulator unchanged.  A root of unity is
// raised to e modulo the order of the roots of unity instead.
int test_compact_power_fmpz_exponent_guard() {
    silex::NumberField field = silex::test::quadratic_field(-1);
    sflint::Fmpz huge;
    sflint::fmpz_set_ui(sflint::FmpzRef(huge), 1);
    sflint::fmpz_mul_2exp(sflint::FmpzRef(huge), sflint::FmpzConstRef(huge),
                          64);
    sflint::fmpz_add_ui(sflint::FmpzRef(huge), sflint::FmpzConstRef(huge), 3);

    silex::Element value(field);
    silex::Element expected(field);
    silex::FactoredElement base(field);
    silex::FactoredElement accumulator(field);
    assert(value.set_si(2));
    assert(base.set_element(value));
    assert(accumulator.one());
    assert(!silex::detail::multiply_factored_element_power_fmpz(
            accumulator, base, sflint::FmpzConstRef(huge)));
    assert(accumulator.length() == 0);

    // i^(2^64 + 3) = i^3 = -i and i^-(2^64 + 3) = i.
    assert(value.gen());
    assert(base.set_element(value));
    assert(silex::detail::multiply_factored_element_power_fmpz(
            accumulator, base, sflint::FmpzConstRef(huge)));
    assert(accumulator.evaluate(value));
    assert(expected.gen());
    assert(expected.negate(expected));
    assert(value.equal(expected));

    sflint::fmpz_neg(sflint::FmpzRef(huge), sflint::FmpzConstRef(huge));
    assert(accumulator.one());
    assert(silex::detail::multiply_factored_element_power_fmpz(
            accumulator, base, sflint::FmpzConstRef(huge)));
    assert(accumulator.evaluate(value));
    assert(expected.gen());
    assert(value.equal(expected));
    return 0;
}

int test_goal_publication_waits_for_kernel_target() {
    using RelationSearchAccess =
            silex::detail::ClassGroupRelationSearchAccess;
    assert(RelationSearchAccess::relation_kernel_row_count_from_dimensions(
                   0, 1, 0) == 1);
    silex::NumberField field = degree_one_field();
    silex::Order order = silex::test::equation_order(field);
    silex::ClassGroupContext context(order);
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 2));
    assert(context.build_factor_base(sflint::FmpzConstRef(bound)));
    silex::detail::ClassUnitTransactionReport audit;
    audit.reset();
    silex::detail::ClassUnitTransactionContext run_context{
            audit,
            nullptr,
            {},
            {},
            false};
    silex::detail::ClassUnitTransactionAccess::set_run_context(
            context, &run_context);

    const silex::FactorBase* base = context.factor_base();
    assert(base != nullptr);
    silex::Relation relation(*base);
    silex::Element alpha(field);
    assert(alpha.set_si(4));
    assert(relation.set_generator(alpha));
    assert(context.append_relation(relation));
    assert(context.relation_rank() == context.generator_count());
    assert(context.relation_kernel_unit_count() == 0);
    assert(!silex::detail::relation_search::publish_and_check_compute_goal(
            context, 1, silex::CertificationMode::unknown));
    assert(!context.has_presentation());

    assert(alpha.set_si(2));
    assert(relation.set_generator(alpha));
    assert(context.append_relation(relation));
    assert(!context.has_presentation());
    assert(silex::detail::relation_search::publish_and_check_compute_goal(
            context, 1, silex::CertificationMode::unknown));
    assert(context.has_presentation());
    assert(context.relation_kernel_unit_count() == 1);
    assert(context.invariant_count() == 0);
    silex::detail::ClassUnitTransactionAccess::set_run_context(context, nullptr);
    return 0;
}

int test_relation_sources_reset_with_factor_base() {
    silex::NumberField field = degree_one_field();
    silex::Order order;
    order = silex::test::equation_order(field);

    silex::ClassGroupContext context(order);
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 3));
    assert(context.build_factor_base(sflint::FmpzConstRef(bound)));

    const silex::FactorBase* base = context.factor_base();
    assert(base != nullptr);
    silex::Relation relation(*base);
    silex::Element alpha(field);
    assert(alpha.set_si(-2));
    assert(relation.set_generator(alpha));
    assert(context.append_relation(
            relation, silex::ClassGroupRelationSource::ClassGenerator));
    assert(context.relation_count() == 1);
    assert(context.relation_source_count(
                   silex::ClassGroupRelationSource::ClassGenerator) == 1);

    assert(!context.append_relation(
            relation, static_cast<silex::ClassGroupRelationSource>(99)));
    assert(context.relation_count() == 1);
    assert(context.relation_source_count(
                   silex::ClassGroupRelationSource::ClassGenerator) == 1);

    assert(set_fmpz_si(bound, 2));
    assert(context.build_factor_base(sflint::FmpzConstRef(bound)));
    assert(context.relation_count() == 0);
    assert(context.relation_source_count(
                   silex::ClassGroupRelationSource::ClassGenerator) == 0);

    silex::ClassGroupRelationSource source =
            silex::ClassGroupRelationSource::Unknown;
    assert(!context.relation_source(source, 0));
    assert(source == silex::ClassGroupRelationSource::Unknown);

    return 0;
}

int test_append_tracks_rank_and_skips_nonrefining_dependent_rows() {
    silex::NumberField field = degree_one_field();
    silex::Order order;
    order = silex::test::equation_order(field);

    silex::ClassGroupContext context(order);
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 3));
    assert(context.build_factor_base(sflint::FmpzConstRef(bound)));
    assert(context.generator_count() == 2);
    assert(context.relation_rank() == 0);
    assert(context.skipped_dependent_relation_count() == 0);

    const silex::FactorBase* base = context.factor_base();
    assert(base != nullptr);
    silex::Relation relation(*base);
    silex::Element alpha(field);

    assert(alpha.set_si(-2));
    assert(relation.set_generator(alpha));
    assert(context.append_relation(relation));
    assert(context.relation_count() == 1);
    assert(context.relation_rank() == 1);
    assert(context.skipped_dependent_relation_count() == 0);
    assert(context.relation_source_count(
                   silex::ClassGroupRelationSource::Supplied) == 1);
    assert(!context.has_presentation());

    assert(alpha.set_si(4));
    assert(relation.set_generator(alpha));
    assert(context.append_relation(relation));
    assert(context.relation_count() == 1);
    assert(context.relation_rank() == 1);
    assert(context.skipped_dependent_relation_count() == 1);
    assert(context.relation_source_count(
                   silex::ClassGroupRelationSource::Supplied) == 1);

    assert(alpha.set_si(-3));
    assert(relation.set_generator(alpha));
    assert(context.append_relation(relation));
    assert(context.relation_count() == 2);
    assert(context.relation_rank() == 2);
    assert(context.skipped_dependent_relation_count() == 1);
    assert(context.relation_source_count(
                   silex::ClassGroupRelationSource::Supplied) == 2);

    assert(context.publish_presentation());
    assert(context.has_presentation());
    assert(context.invariant_count() == 0);

    sflint::Fmpz order_out;
    assert(context.order(sflint::FmpzRef(order_out)));
    assert(sflint::fmpz_equal_si(order_out, 1));

    sflint::FmpzMat rows(2, 2);
    assert(context.relations(sflint::FmpzMatRef(rows)));
    assert(mat_entry_is_si(rows, 0, 0, 1));
    assert(mat_entry_is_si(rows, 0, 1, 0));
    assert(mat_entry_is_si(rows, 1, 0, 0));
    assert(mat_entry_is_si(rows, 1, 1, 1));

    silex::Element generator(field);
    assert(context.relation_generator(generator, 0));
    assert(generator.equal_si(-2));
    assert(context.relation_generator(generator, 1));
    assert(generator.equal_si(-3));

    return 0;
}

int test_append_keeps_index_refining_dependent_rows() {
    silex::NumberField field = degree_one_field();
    silex::Order order;
    order = silex::test::equation_order(field);

    silex::ClassGroupContext context(order);
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 2));
    assert(context.build_factor_base(sflint::FmpzConstRef(bound)));

    const silex::FactorBase* base = context.factor_base();
    assert(base != nullptr);
    silex::Relation relation(*base);
    silex::Element alpha(field);

    assert(alpha.set_si(4));
    assert(relation.set_generator(alpha));
    assert(context.append_relation(relation));
    assert(context.relation_count() == 1);
    assert(context.relation_rank() == 1);
    assert(context.publish_presentation());

    sflint::Fmpz order_out;
    assert(context.order(sflint::FmpzRef(order_out)));
    assert(sflint::fmpz_equal_si(order_out, 2));

    assert(alpha.set_si(2));
    assert(relation.set_generator(alpha));
    assert(context.append_relation(relation));
    assert(context.relation_count() == 2);
    assert(context.relation_rank() == 1);
    assert(context.skipped_dependent_relation_count() == 0);
    assert(!context.has_presentation());
    assert(context.publish_presentation());
    assert(context.order(sflint::FmpzRef(order_out)));
    assert(sflint::fmpz_equal_si(order_out, 1));
    assert(context.relation_kernel_unit_count() == 1);

    return 0;
}

// The one-pass nonprincipal scan in build_nonprincipal_indices must agree
// with the per-prime factor_base_prime_is_principal calls, including whether
// the build fails.
void assert_nonprincipal_matches_per_prime(silex::ClassGroupContext& context,
                                           const silex::FactorBase& base) {
    std::vector<slong> one_pass{WORD(-7)};
    const bool one_pass_ok =
            silex::detail::relation_search::build_nonprincipal_indices(
                    one_pass, context, base);

    std::vector<slong> per_prime;
    bool per_prime_ok = true;
    for (slong i = 0; i < base.length(); ++i) {
        bool principal = false;
        if (!context.factor_base_prime_is_principal(principal, i)) {
            per_prime_ok = false;
            break;
        }
        if (!principal) {
            per_prime.push_back(i);
        }
    }

    assert(one_pass_ok == per_prime_ok);
    if (one_pass_ok) {
        assert(one_pass == per_prime);
    }
}

// Appends the generator as a search relation (dependent rows kept, as the
// relation search does) when it factors over the factor base, then compares
// the nonprincipal scans.
void append_and_compare_nonprincipal(silex::ClassGroupContext& context,
                                     const silex::Element& alpha,
                                     slong& appended) {
    const silex::FactorBase* base = context.factor_base();
    assert(base != nullptr);
    silex::Relation relation(*base);
    if (!relation.set_generator(alpha)) {
        return;
    }
    const slong before = context.relation_count();
    bool skipped = true;
    assert(silex::detail::ClassGroupRelationSearchAccess::
                   append_search_relation(skipped, context, relation));
    if (!skipped) {
        assert(context.relation_count() == before + 1);
        ++appended;
    }
    assert_nonprincipal_matches_per_prime(context, *context.factor_base());
}

void compare_nonprincipal_on_field(const silex::NumberField& field,
                                   slong bound_si,
                                   slong max_a,
                                   slong max_b) {
    silex::Order order;
    order = silex::test::verified_maximal_order(
            silex::test::equation_order(field));
    silex::ClassGroupContext context(order);
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, bound_si));
    assert(context.build_factor_base(sflint::FmpzConstRef(bound)));
    assert(context.generator_count() > 0);
    assert_nonprincipal_matches_per_prime(context, *context.factor_base());

    slong appended = 0;
    silex::Element alpha(field);
    sflint::FmpqPoly polynomial;
    for (slong b = 0; b <= max_b; ++b) {
        for (slong a = -max_a; a <= max_a; ++a) {
            if (a == 0 && b == 0) {
                continue;
            }
            sflint::fmpq_poly_zero(polynomial);
            sflint::fmpq_poly_set_coeff_si(polynomial, 1, b);
            sflint::fmpq_poly_set_coeff_si(polynomial, 0, a);
            assert(alpha.set_fmpq_poly(sflint::FmpqPolyConstRef(polynomial)));
            append_and_compare_nonprincipal(context, alpha, appended);
        }
    }
    // Inverses give -1 entries.
    for (slong a = 2; a <= max_a; ++a) {
        assert(alpha.set_si_over_si(1, a));
        append_and_compare_nonprincipal(context, alpha, appended);
    }
    assert(appended > 0);

    // The incremental (default dependent-row policy) relation store.
    silex::ClassGroupContext incremental(order);
    assert(incremental.build_factor_base(sflint::FmpzConstRef(bound)));
    for (slong a = 2; a <= max_a; ++a) {
        assert(alpha.set_si(a));
        (void)incremental.try_append_generator_relation(alpha);
        assert_nonprincipal_matches_per_prime(incremental,
                                              *incremental.factor_base());
    }

    // A base shorter than the generator count scans only its prefix.
    silex::ClassGroupContext smaller(order);
    sflint::Fmpz small_bound;
    assert(set_fmpz_si(small_bound, 3));
    assert(smaller.build_factor_base(sflint::FmpzConstRef(small_bound)));
    if (smaller.generator_count() < context.generator_count()) {
        assert_nonprincipal_matches_per_prime(context,
                                              *smaller.factor_base());
        // A base longer than the generator count fails in both scans.
        assert_nonprincipal_matches_per_prime(smaller,
                                              *context.factor_base());
        std::vector<slong> out;
        assert(!silex::detail::relation_search::build_nonprincipal_indices(
                out, smaller, *context.factor_base()));
    }
}

int test_nonprincipal_indices_one_pass_matches_per_prime() {
    // Q with hand-picked rows: entry 2 (4), entries -1 (1/2, 1/3), entry 1
    // (-2) and a row with two nonzero entries (6).
    {
        silex::NumberField field = degree_one_field();
        silex::Order order;
        order = silex::test::equation_order(field);
        silex::ClassGroupContext context(order);
        sflint::Fmpz bound;
        assert(set_fmpz_si(bound, 5));
        assert(context.build_factor_base(sflint::FmpzConstRef(bound)));
        assert(context.generator_count() == 3);
        silex::Element alpha(field);
        slong appended = 0;

        std::vector<slong> nonprincipal;
        assert(silex::detail::relation_search::build_nonprincipal_indices(
                nonprincipal, context, *context.factor_base()));
        assert((nonprincipal == std::vector<slong>{0, 1, 2}));

        assert(alpha.set_si(4));
        append_and_compare_nonprincipal(context, alpha, appended);
        assert(context.relation_count() == 1);
        assert(silex::detail::relation_search::build_nonprincipal_indices(
                nonprincipal, context, *context.factor_base()));
        assert((nonprincipal == std::vector<slong>{0, 1, 2}));

        assert(alpha.set_si(6));
        append_and_compare_nonprincipal(context, alpha, appended);
        assert(context.relation_count() == 2);
        assert(silex::detail::relation_search::build_nonprincipal_indices(
                nonprincipal, context, *context.factor_base()));
        assert((nonprincipal == std::vector<slong>{0, 1, 2}));

        assert(alpha.set_si_over_si(1, 3));
        append_and_compare_nonprincipal(context, alpha, appended);
        assert(silex::detail::relation_search::build_nonprincipal_indices(
                nonprincipal, context, *context.factor_base()));
        assert((nonprincipal == std::vector<slong>{0, 2}));

        assert(alpha.set_si(-2));
        append_and_compare_nonprincipal(context, alpha, appended);
        assert(alpha.set_si_over_si(1, 2));
        append_and_compare_nonprincipal(context, alpha, appended);
        assert(silex::detail::relation_search::build_nonprincipal_indices(
                nonprincipal, context, *context.factor_base()));
        assert((nonprincipal == std::vector<slong>{2}));
        assert(appended >= 5);

        // An empty base succeeds without consulting the context; a context
        // without a factor base fails like the per-prime calls.
        silex::FactorBase empty;
        nonprincipal.assign(2, WORD(5));
        assert(silex::detail::relation_search::build_nonprincipal_indices(
                nonprincipal, context, empty));
        assert(nonprincipal.empty());
        silex::ClassGroupContext no_base(order);
        assert_nonprincipal_matches_per_prime(no_base, *context.factor_base());
        assert(!silex::detail::relation_search::build_nonprincipal_indices(
                nonprincipal, no_base, *context.factor_base()));
    }

    compare_nonprincipal_on_field(quadratic_field(-5), 30, 8, 2);
    compare_nonprincipal_on_field(quadratic_field(10), 30, 8, 2);
    compare_nonprincipal_on_field(shifted_quadratic_field(-1, 5), 30, 8, 2);
    compare_nonprincipal_on_field(cubic_field(0, -2), 20, 6, 1);
    return 0;
}

int test_factor_base_prime_search_masks() {
    silex::NumberField field = degree_one_field();
    silex::Order order;
    order = silex::test::equation_order(field);

    silex::ClassGroupContext context(order);
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 3));
    assert(context.build_factor_base(sflint::FmpzConstRef(bound)));
    assert(context.generator_count() == 2);

    bool principal = true;
    bool covered = true;
    assert(!context.factor_base_prime_is_principal(principal, -1));
    assert(principal);
    assert(!context.factor_base_prime_is_hnf_covered(covered, 2));
    assert(covered);

    assert(context.factor_base_prime_is_principal(principal, 0));
    assert(!principal);
    assert(context.factor_base_prime_is_principal(principal, 1));
    assert(!principal);
    assert(context.factor_base_prime_is_hnf_covered(covered, 0));
    assert(!covered);
    assert(context.factor_base_prime_is_hnf_covered(covered, 1));
    assert(!covered);

    const silex::FactorBase* base = context.factor_base();
    assert(base != nullptr);
    silex::Relation relation(*base);
    silex::Element alpha(field);

    assert(alpha.set_si(-2));
    assert(relation.set_generator(alpha));
    assert(context.append_relation(relation));
    assert(context.factor_base_prime_is_principal(principal, 0));
    assert(principal);
    assert(context.factor_base_prime_is_principal(principal, 1));
    assert(!principal);
    assert(context.factor_base_prime_is_hnf_covered(covered, 0));
    assert(covered);
    assert(context.factor_base_prime_is_hnf_covered(covered, 1));
    assert(!covered);

    assert(alpha.set_si(4));
    assert(relation.set_generator(alpha));
    assert(context.append_relation(relation));
    assert(context.skipped_dependent_relation_count() == 1);
    assert(context.factor_base_prime_is_principal(principal, 0));
    assert(principal);
    assert(context.factor_base_prime_is_hnf_covered(covered, 0));
    assert(covered);

    assert(alpha.set_si(-3));
    assert(relation.set_generator(alpha));
    assert(context.append_relation(relation));
    assert(context.factor_base_prime_is_principal(principal, 0));
    assert(principal);
    assert(context.factor_base_prime_is_principal(principal, 1));
    assert(principal);
    assert(context.factor_base_prime_is_hnf_covered(covered, 0));
    assert(covered);
    assert(context.factor_base_prime_is_hnf_covered(covered, 1));
    assert(covered);

    return 0;
}

int test_compute_candidate_coordinate_search() {
    silex::NumberField field = degree_one_field();
    silex::Order order;
    order = silex::test::equation_order(field);

    silex::ClassGroupContext context;
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 2));
    assert(context.compute_candidate(order, sflint::FmpzConstRef(bound)));
    assert(context.has_presentation());
    assert(context.generator_count() == 1);
    assert(context.relation_count() == 1);
    assert(context.invariant_count() == 0);
    assert(context.relation_kernel_unit_count() == 0);
    assert(context.relation_source_count(
                   silex::ClassGroupRelationSource::Search) == 1);
    assert(context.relation_source_count(
                   silex::ClassGroupRelationSource::Supplied) == 0);

    silex::ClassGroupRelationSource source =
            silex::ClassGroupRelationSource::Unknown;
    assert(context.relation_source(source, 0));
    assert(source == silex::ClassGroupRelationSource::Search);

    sflint::Fmpz order_out;
    assert(context.order(sflint::FmpzRef(order_out)));
    assert(sflint::fmpz_equal_si(order_out, 1));

    sflint::FmpzMat rows(1, 1);
    assert(context.relations(sflint::FmpzMatRef(rows)));
    assert(mat_entry_is_si(rows, 0, 0, -1) ||
           mat_entry_is_si(rows, 0, 0, 1));

    silex::Element generator(field);
    assert(context.relation_generator(generator, 0));
    assert(generator.equal_si(-2) || generator.equal_si(2));

    return 0;
}

int test_compute_candidate_skips_principal_prime_lattice_search() {
    silex::NumberField field = degree_one_field();
    silex::Order order;
    order = silex::test::equation_order(field);

    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 3));

    silex::ClassGroupCandidateOptions options;
    options.max_candidates = 6;

    silex::ClassGroupContext context;
    assert(context.compute_candidate(order, sflint::FmpzConstRef(bound),
                                     options));
    assert(context.has_presentation());
    assert(context.generator_count() == 2);
    assert(context.relation_count() == 2);
    assert(context.invariant_count() == 0);
    assert(context.relation_source_count(
                   silex::ClassGroupRelationSource::Search) == 2);

    sflint::FmpzMat rows(2, 2);
    assert(context.relations(sflint::FmpzMatRef(rows)));
    assert(mat_entry_is_si(rows, 0, 0, -1) ||
           mat_entry_is_si(rows, 0, 0, 1));
    assert(mat_entry_is_si(rows, 0, 1, 0));
    assert(mat_entry_is_si(rows, 1, 0, 0));
    assert(mat_entry_is_si(rows, 1, 1, -1) ||
           mat_entry_is_si(rows, 1, 1, 1));

    return 0;
}

int test_compute_candidate_ideal_lattice_search() {
    silex::NumberField field = degree_one_field();
    silex::Order order;
    order = silex::test::equation_order(field);

    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 2));

    silex::ClassGroupCandidateOptions options;

    silex::ClassGroupContext context;
    assert(context.compute_candidate(order, sflint::FmpzConstRef(bound),
                                     options));
    assert(context.has_presentation());
    assert(context.generator_count() == 1);
    assert(context.relation_count() == 1);
    assert(context.invariant_count() == 0);
    assert(context.relation_source_count(
                   silex::ClassGroupRelationSource::Search) == 1);

    sflint::FmpzMat rows(1, 1);
    assert(context.relations(sflint::FmpzMatRef(rows)));
    assert(mat_entry_is_si(rows, 0, 0, -1) ||
           mat_entry_is_si(rows, 0, 0, 1));

    silex::Element generator(field);
    assert(context.relation_generator(generator, 0));
    assert(generator.equal_si(-2) || generator.equal_si(2));

    silex::ClassGroupCandidateOptions limited = options;
    limited.max_candidates = 0;
    silex::ClassGroupContext limited_context;
    assert(!limited_context.compute_candidate(order, sflint::FmpzConstRef(bound),
                                              limited));
    assert(!limited_context.has_presentation());

    return 0;
}

int test_compute_candidate_small_quadratic_policy() {
    silex::NumberField field = quadratic_field(-5);
    silex::Order equation_order;
    silex::Order maximal_order(field);
    equation_order = silex::test::equation_order(field);
    assert(maximal_order.maximal_order(equation_order));
    assert(maximal_order.is_maximal());

    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 2));

    silex::ClassGroupCandidateOptions options;
    options.max_candidates = 128;
    silex::ClassGroupContext context;
    assert(context.compute_candidate(maximal_order,
                                     sflint::FmpzConstRef(bound), options));
    assert(context.has_presentation());
    assert(context.generator_count() == 1);
    assert(context.relation_count() >= 2);
    assert(context.relation_source_count(
                   silex::ClassGroupRelationSource::Search) ==
           context.relation_count());

    sflint::Fmpz order_out;
    assert(context.order(sflint::FmpzRef(order_out)));
    assert(sflint::fmpz_equal_si(order_out, 2));

    sflint::FmpzMat rows(context.relation_count(), 1);
    assert(context.relations(sflint::FmpzMatRef(rows)));
    bool found_refining_relation = false;
    for (slong row = 0; row < context.relation_count(); ++row) {
        found_refining_relation = found_refining_relation ||
                mat_entry_is_si(rows, row, 0, 2) ||
                mat_entry_is_si(rows, row, 0, -2);
    }
    assert(found_refining_relation);

    return 0;
}

int test_compute_candidate_proven_quadratic() {
    silex::NumberField imaginary_field = quadratic_field(-5);
    silex::Order imaginary_equation;
    silex::Order imaginary_maximal(imaginary_field);
    imaginary_equation = silex::test::equation_order(imaginary_field);
    assert(imaginary_maximal.maximal_order(imaginary_equation));
    assert(imaginary_maximal.is_maximal());

    sflint::Fmpz bound;
    assert(silex::factor_base_class_group_bound(
            sflint::FmpzRef(bound), imaginary_maximal));
    assert(sflint::fmpz_equal_si(bound, 2));

    silex::ClassGroupCandidateOptions options;
    options.max_candidates = 128;
    options.max_relations = 16;

    silex::ClassGroupContext existing;
    assert(existing.compute_candidate(imaginary_maximal,
                                      sflint::FmpzConstRef(bound), options));
    assert_unknown_class_group_certification(existing);
    assert(!existing.try_certify_quadratic(
            silex::CertificationMode::unknown));
    sflint::Fmpz order_out;
    assert(existing.order(sflint::FmpzRef(order_out)));
    assert(sflint::fmpz_equal_si(order_out, 2));
    assert(existing.factor_base_generation_status() ==
           silex::ProofState::verified);
    assert(existing.check_factor_base_generation_bound(
            sflint::FmpzConstRef(bound)));
    assert(existing.try_certify_quadratic(
            silex::CertificationMode::proven));
    assert_proven_class_group_certification(existing);

    assert(existing.order(sflint::FmpzRef(order_out)));
    assert(sflint::fmpz_equal_si(order_out, 2));
    assert(existing.factor_base_generation_record_count() > 0);

    silex::ClassGroupContext proven_imaginary;
    silex::ClassGroupCandidateOptions proven_options;
    proven_options.max_candidates = 128;
    proven_options.max_relations = 16;
    assert(class_group_bound_at_least_two(bound, imaginary_maximal));
    assert(sflint::fmpz_equal_si(bound, 2));
    assert(proven_options.max_candidates == 128);
    assert(proven_options.max_relations == 16);
    assert(proven_imaginary.compute_candidate(
            imaginary_maximal, sflint::FmpzConstRef(bound), proven_options));
    assert_unknown_class_group_certification(proven_imaginary);
    assert(proven_imaginary.check_factor_base_generation_bound(
            sflint::FmpzConstRef(bound)));
    assert(proven_imaginary.try_certify_quadratic(
            silex::CertificationMode::proven));
    assert_proven_class_group_certification(proven_imaginary);
    // The exact route (h_cand = h(D) = 2) stores a verified saturation
    // record at ell = 2.
    assert(proven_imaginary.relation_saturation_record_count() == 1);
    auto imaginary_record = proven_imaginary.relation_saturation_record(0);
    assert(imaginary_record.has_value());
    assert(sflint::fmpz_equal_si(imaginary_record->ell, 2));
    assert(imaginary_record->status == silex::ProofState::verified);
    assert(proven_imaginary.order(sflint::FmpzRef(order_out)));
    assert(sflint::fmpz_equal_si(order_out, 2));
    assert(proven_imaginary.relation_count() >= 2);

    bool has_refining_relation = false;
    sflint::FmpzMat rows(proven_imaginary.relation_count(),
                         proven_imaginary.generator_count());
    assert(proven_imaginary.relations(sflint::FmpzMatRef(rows)));
    for (slong i = 0; i < proven_imaginary.relation_count(); ++i) {
        if (mat_entry_is_si(rows, i, 0, 2) ||
            mat_entry_is_si(rows, i, 0, -2)) {
            has_refining_relation = true;
        }
    }
    assert(has_refining_relation);

    silex::NumberField real_field = quadratic_field(2);
    silex::Order real_order;
    real_order = silex::test::equation_order(real_field);
    assert(real_order.is_maximal());
    proven_options = silex::ClassGroupCandidateOptions{};
    proven_options.max_candidates = 256;
    proven_options.max_relations = 32;
    assert(class_group_bound_at_least_two(bound, real_order));
    assert(sflint::fmpz_equal_si(bound, 2));
    assert(proven_options.max_candidates == 256);
    assert(proven_options.max_relations == 32);

    silex::ClassGroupContext proven_real;
    assert(proven_real.compute_candidate(real_order,
                                         sflint::FmpzConstRef(bound),
                                         proven_options));
    assert_unknown_class_group_certification(proven_real);
    assert(proven_real.check_factor_base_generation_bound(
            sflint::FmpzConstRef(bound)));
    assert(proven_real.try_certify_quadratic(
            silex::CertificationMode::proven));
    // h_cand = 1 with verified generation proves h = 1 without any units,
    // so the class group is proven but no unit or regulator proof is
    // claimed.
    assert(proven_real.certification_status() ==
           silex::CertificationMode::proven);
    assert(proven_real.factor_base_generation_status() ==
           silex::ProofState::verified);
    assert(proven_real.factor_base_generation_checked_status() ==
           silex::ProofState::verified);
    assert(proven_real.relation_saturation_status() ==
           silex::ProofState::verified);
    assert(proven_real.unit_proof_status() == silex::ProofState::not_checked);
    assert(proven_real.regulator_proof_status() ==
           silex::ProofState::not_checked);
    assert(proven_real.relation_saturation_record_count() == 0);
    assert(proven_real.order(sflint::FmpzRef(order_out)));
    assert(sflint::fmpz_is_one(order_out));

    return 0;
}

// The silex::detail ideal shortcuts take caller-supplied generators, but
// they store only the HNF of the ideal those generators determine (see the
// comment above detail::multiply_integral_ideal_by_two_generator in
// src/ideal/ideal.cpp).  A "false" generator, here a pair a caller might take
// for a prime above 2, yields a true ideal that is equal to the public-API
// ideal with the same generators, so a proven class group's discrete
// logarithm sees the same ideal on both routes and the shortcuts leave the
// group's labels unchanged.
int test_detail_ideal_shortcuts_reach_labelled_dlog_as_true_ideals() {
    silex::NumberField field = quadratic_field(-5);
    silex::Order equation;
    silex::Order order(field);
    equation = silex::test::equation_order(field);
    assert(order.maximal_order(equation));

    sflint::Fmpz bound;
    assert(class_group_bound_at_least_two(bound, order));
    silex::ClassGroupCandidateOptions options;
    options.max_candidates = 128;
    options.max_relations = 16;
    silex::ClassGroupContext context;
    assert(context.compute_candidate(order, sflint::FmpzConstRef(bound),
                                     options));
    assert(context.check_factor_base_generation_bound(
            sflint::FmpzConstRef(bound)));
    assert(context.try_certify_quadratic(silex::CertificationMode::proven));
    assert_proven_class_group_certification(context);
    sflint::Fmpz class_order;
    assert(context.order(sflint::FmpzRef(class_order)));
    assert(sflint::fmpz_equal_si(class_order, 2));

    silex::Element theta(field);
    silex::OrderElement theta_order(order);
    silex::OrderElement one(order);
    silex::OrderElement theta_plus_one(order);
    silex::OrderElement two_element(order);
    assert(theta.gen());
    assert(theta_order.set_element(theta));
    assert(one.set_si(1));
    assert(two_element.set_si(2));
    assert(theta_plus_one.add(theta_order, one));
    sflint::Fmpz two;
    sflint::fmpz_set_ui(two, 2);

    // Public route for a O + beta O: the sum of the two principal ideals.
    auto public_two_generator = [&](silex::Ideal& out,
                                    const silex::OrderElement& beta) {
        silex::Ideal scalar_ideal(order);
        silex::Ideal element_ideal(order);
        return scalar_ideal.set_principal(two_element) &&
               element_ideal.set_principal(beta) &&
               out.add(scalar_ideal, element_ideal);
    };
    auto class_coordinate = [&](const silex::Ideal& ideal, slong expected) {
        silex::FractionalIdeal fractional(order);
        silex::FractionalIdeal shortcut_fractional(order);
        sflint::FmpzMat coords(1, 1);
        sflint::FmpzMat shortcut_coords(1, 1);
        return fractional.set_integral(ideal) &&
               silex::detail::set_integral_ideal_known_hnf(
                       shortcut_fractional, ideal) &&
               shortcut_fractional.equal(fractional) &&
               context.ideal_class_coordinates(sflint::FmpzMatRef(coords),
                                               fractional) &&
               context.ideal_class_coordinates(
                       sflint::FmpzMatRef(shortcut_coords),
                       shortcut_fractional) &&
               mat_entry_is_si(coords, 0, 0, expected) &&
               mat_entry_is_si(shortcut_coords, 0, 0, expected);
    };

    // (2, 1 + theta) is the nonprincipal prime above 2.
    silex::Ideal prime_two(order);
    silex::Ideal public_prime_two(order);
    assert(silex::detail::set_known_two_generator_ideal(
            prime_two, sflint::FmpzConstRef(two), theta_plus_one));
    assert(public_two_generator(public_prime_two, theta_plus_one));
    assert(prime_two.equal(public_prime_two));
    assert(prime_two.known_principal_generator() == nullptr);
    assert(class_coordinate(prime_two, 1));

    // (2, theta) contains 2 and theta^2 = -5, so it is the unit ideal, not a
    // prime above 2; the shortcut stores O and the class is trivial.
    silex::Ideal false_prime(order);
    silex::Ideal public_false_prime(order);
    assert(silex::detail::set_known_two_generator_ideal(
            false_prime, sflint::FmpzConstRef(two), theta_order));
    assert(public_two_generator(public_false_prime, theta_order));
    assert(false_prime.equal(public_false_prime));
    assert(false_prime.is_one());
    assert(class_coordinate(false_prime, 0));

    // P2 (2, 1 + theta) = P2^2 = (2), and P2 (2, theta) = P2.
    silex::Ideal square(order);
    silex::Ideal public_square(order);
    assert(silex::detail::multiply_integral_ideal_by_two_generator(
            square, prime_two, sflint::FmpzConstRef(two), theta_plus_one));
    assert(public_square.multiply(public_prime_two, public_prime_two));
    assert(square.equal(public_square));
    assert(class_coordinate(square, 0));
    silex::Ideal times_unit_ideal(order);
    assert(silex::detail::multiply_integral_ideal_by_two_generator(
            times_unit_ideal, prime_two, sflint::FmpzConstRef(two),
            theta_order));
    assert(times_unit_ideal.equal(public_prime_two));
    assert(class_coordinate(times_unit_ideal, 1));

    // 2 P2 is in the class of P2; (1/2) P2 is not integral, so the element
    // shortcut refuses it and leaves its output unchanged.
    silex::Element two_field(field);
    silex::Element half(field);
    assert(two_field.set_si(2));
    assert(half.set_si_over_si(1, 2));
    silex::Ideal doubled(order);
    silex::Ideal public_doubled(order);
    silex::Ideal principal_two(order);
    assert(silex::detail::multiply_integral_ideal_by_element(
            doubled, prime_two, two_field));
    assert(principal_two.set_principal(two_element));
    assert(public_doubled.multiply(principal_two, public_prime_two));
    assert(doubled.equal(public_doubled));
    assert(class_coordinate(doubled, 1));
    assert(!silex::detail::multiply_integral_ideal_by_element(
            doubled, prime_two, half));
    assert(doubled.equal(public_doubled));

    assert_proven_class_group_certification(context);
    assert(context.order(sflint::FmpzRef(class_order)));
    assert(sflint::fmpz_equal_si(class_order, 2));
    return 0;
}

// A successful real-quadratic try_certify_quadratic, and
// try_certify_trivial_quotient, prove h = 1, so no prime needs a saturation
// record; both clear stale ell-records and the proof records behind them.
int test_certify_real_quadratic_clears_saturation_records() {
    silex::NumberField field = quadratic_field(2);
    silex::Order order;
    order = silex::test::equation_order(field);
    assert(order.is_maximal());

    sflint::Fmpz bound;
    assert(class_group_bound_at_least_two(bound, order));
    silex::ClassGroupCandidateOptions options;
    options.max_candidates = 256;
    options.max_relations = 32;

    silex::OrderUnitGroup units;
    assert(units.compute(order));
    assert(units.certification_status() == silex::CertificationMode::proven);

    sflint::Fmpz two;
    assert(set_fmpz_si(two, 2));
    auto prepare_context = [&](silex::ClassGroupContext& context) noexcept {
        assert(context.compute_candidate(order, sflint::FmpzConstRef(bound),
                                         options));
        assert(context.check_factor_base_generation_bound(
                sflint::FmpzConstRef(bound)));
        assert(context.try_certify_with_units(
                units, silex::CertificationMode::unknown, 80));

        // Saturation at every prime up to 2 leaves an ell = 2 record backed
        // by an ell = 2 proof record.
        sflint::Fmpz index_bound;
        sflint::Fmpz aux_bound;
        assert(set_fmpz_si(index_bound, 2));
        assert(set_fmpz_si(aux_bound, 31));
        assert(CertificationAccess::
                       try_prove_relation_saturation_index_bound_with_units(
                               context, units,
                               sflint::FmpzConstRef(index_bound),
                               sflint::FmpzConstRef(aux_bound)));
        assert(context.relation_saturation_record_count() == 1);
        silex::ProofState status = silex::ProofState::not_checked;
        slong rank = -1;
        slong target_rank = -1;
        slong local_primes = -1;
        assert(CertificationAccess::relation_saturation_proof_record(
                context, sflint::FmpzConstRef(two), status, rank,
                target_rank, local_primes));
    };
    auto assert_cleared = [&](const silex::ClassGroupContext& context)
            noexcept {
        assert(context.certification_status() ==
               silex::CertificationMode::proven);
        assert(context.relation_saturation_status() ==
               silex::ProofState::verified);
        assert(context.relation_saturation_record_count() == 0);
        silex::ProofState status = silex::ProofState::not_checked;
        slong rank = -1;
        slong target_rank = -1;
        slong local_primes = -1;
        assert(!CertificationAccess::relation_saturation_proof_record(
                context, sflint::FmpzConstRef(two), status, rank,
                target_rank, local_primes));
    };

    silex::ClassGroupContext context;
    prepare_context(context);
    assert(context.try_certify_quadratic(silex::CertificationMode::proven));
    assert_cleared(context);

    silex::ClassGroupContext trivial_context;
    prepare_context(trivial_context);
    assert(trivial_context.try_certify_trivial_quotient(
            silex::CertificationMode::proven));
    assert_cleared(trivial_context);
    return 0;
}

int test_default_maximal_quadratic_proven_policy() {
    auto check_imaginary = [](slong radicand,
                              slong expected_order,
                              slong expected_invariant) noexcept {
        silex::NumberField field = quadratic_field(radicand);
        silex::Order equation = silex::test::equation_order(field);
        silex::Order maximal(field);
        assert(maximal.maximal_order(equation));
        assert(maximal.is_maximal());

        sflint::Fmpz bound;
        assert(class_group_bound_at_least_two(bound, maximal));
        silex::ClassGroupCandidateOptions options;
        silex::ClassGroupContext context;
        assert(context.compute_candidate(
                maximal, sflint::FmpzConstRef(bound), options));
        assert_unknown_class_group_certification(context);
        assert(context.check_factor_base_generation_bound(
                sflint::FmpzConstRef(bound)));
        assert(context.try_certify_quadratic(
                silex::CertificationMode::proven));
        assert_proven_class_group_certification(context);

        sflint::Fmpz value;
        assert(context.order(sflint::FmpzRef(value)));
        assert(sflint::fmpz_equal_si(value, expected_order));
        assert(context.invariant_count() == 1);
        assert(context.invariant(sflint::FmpzRef(value), 0));
        assert(sflint::fmpz_equal_si(value, expected_invariant));
    };

    check_imaginary(-14, 4, 4);
    check_imaginary(-47, 5, 5);

    return 0;
}

int test_nonmaximal_quadratic_candidate_rejection_preserves_output() {
    silex::NumberField field = quadratic_field(-47);
    silex::Order equation = silex::test::equation_order(field);
    silex::Order maximal(field);
    assert(!equation.is_maximal());
    assert(maximal.maximal_order(equation));
    assert(maximal.is_maximal());

    sflint::Fmpz bound;
    assert(class_group_bound_at_least_two(bound, maximal));
    silex::ClassGroupCandidateOptions options;

    silex::ClassGroupContext fresh;
    assert(!fresh.compute_candidate(
            equation, sflint::FmpzConstRef(bound), options));
    assert(!fresh.has_factor_base());
    assert(!fresh.has_presentation());

    silex::ClassGroupContext preserved;
    assert(preserved.compute_candidate(
            maximal, sflint::FmpzConstRef(bound), options));
    assert(preserved.check_factor_base_generation_bound(
            sflint::FmpzConstRef(bound)));
    assert(preserved.try_certify_quadratic(
            silex::CertificationMode::proven));
    assert_proven_class_group_certification(preserved);
    const slong relation_count_before = preserved.relation_count();
    const auto relations_before = preserved.relations();
    const auto generators_before = preserved.invariant_generator_matrix();
    const auto order_before = preserved.order();
    assert(relations_before.has_value());
    assert(generators_before.has_value());
    assert(order_before.has_value());

    assert(!preserved.compute_candidate(
            equation, sflint::FmpzConstRef(bound), options));
    assert(silex::same_order_parent(preserved.parent(), &maximal));
    assert(preserved.relation_count() == relation_count_before);
    assert_proven_class_group_certification(preserved);

    const auto relations_after = preserved.relations();
    const auto generators_after = preserved.invariant_generator_matrix();
    const auto order_after = preserved.order();
    assert(relations_after.has_value());
    assert(generators_after.has_value());
    assert(order_after.has_value());
    assert(sflint::fmpz_mat_equal(*relations_before, *relations_after));
    assert(sflint::fmpz_mat_equal(*generators_before, *generators_after));
    assert(sflint::fmpz_equal(*order_before, *order_after));

    return 0;
}

int test_compute_candidate_random_product_relation_cubic() {
    silex::NumberField field = cubic_field(-2, -5);
    silex::Order equation_order;
    silex::Order maximal_order(field);
    equation_order = silex::test::equation_order(field);
    assert(maximal_order.maximal_order(equation_order));
    assert(maximal_order.is_maximal());

    sflint::Fmpz bound;
    assert(silex::factor_base_class_group_bound(
            sflint::FmpzRef(bound), maximal_order));

    silex::ClassGroupCandidateOptions options;
    options.max_candidates = 5000;
    options.max_relations = 500;

    silex::ClassGroupContext context;
    assert(context.compute_candidate(maximal_order,
                                     sflint::FmpzConstRef(bound), options));
    assert(context.has_presentation());
    assert(context.factor_base() != nullptr);
    assert(context.factor_base()->length() >= 3);
    assert(context.relation_source_count(
                   silex::ClassGroupRelationSource::RandomProduct) > 0);

    sflint::Fmpz order_out;
    assert(context.order(sflint::FmpzRef(order_out)));
    assert(sflint::fmpz_equal_si(order_out, 2));

    return 0;
}

int test_one_large_prime_match_cubic() {
    silex::NumberField field = cubic_field(-6, -10);
    silex::Order equation_order;
    silex::Order maximal_order(field);
    equation_order = silex::test::equation_order(field);
    assert(maximal_order.maximal_order(equation_order));
    assert(maximal_order.is_maximal());

    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 3));

    silex::ClassGroupContext context(maximal_order);
    assert(context.build_factor_base(sflint::FmpzConstRef(bound)));

    sflint::FmpzMat coordinates(1, maximal_order.degree());
    silex::OrderElement order_element(maximal_order);
    silex::Element element(field);
    auto scan_until_large_prime_match = [&]() noexcept {
        const slong relation_matches_before =
                context.relation_source_count(
                        silex::ClassGroupRelationSource::LargePrimeMatch);
        const slong skipped_before =
                context.skipped_dependent_relation_count();
        for (slong a = -10; a <= 10; ++a) {
            for (slong b = -10; b <= 10; ++b) {
                for (slong c = -10; c <= 10; ++c) {
                    bool partial_throttle_exit = false;
                    sflint::fmpz_mat_zero(sflint::FmpzMatRef(coordinates));
                    sflint::fmpz_set_si(
                            sflint::fmpz_mat_entry(coordinates, 0, 0), a);
                    sflint::fmpz_set_si(
                            sflint::fmpz_mat_entry(coordinates, 0, 1), b);
                    sflint::fmpz_set_si(
                            sflint::fmpz_mat_entry(coordinates, 0, 2), c);
                    assert(order_element.set_coordinates(
                            sflint::FmpzMatConstRef(coordinates)));
                    assert(order_element.get_element(element));
                    assert(context.try_append_generator_relation(
                            partial_throttle_exit, element,
                            silex::ClassGroupRelationSource::Search));
                    if (partial_throttle_exit ||
                        context.relation_source_count(
                                silex::ClassGroupRelationSource::
                                        LargePrimeMatch) >
                                relation_matches_before ||
                        context.skipped_dependent_relation_count() >
                                skipped_before) {
                        return partial_throttle_exit;
                    }
                }
            }
        }
        return false;
    };

    assert(!scan_until_large_prime_match());
    assert(context.relation_source_count(
                   silex::ClassGroupRelationSource::LargePrimeMatch) > 0);
    assert(context_relation_rows_match_exact_generators(context));
    assert(silex::detail::ClassGroupRelationSearchAccess::
                           direct_partial_residue_block_cache_size(context) >
            0);

    const silex::FactorBase* base = context.factor_base();
    assert(base != nullptr);
    const slong threshold =
            base->length() > 4 ? 2 * base->length() : 8;
    bool throttled = false;
    for (slong i = 0; i < threshold; ++i) {
        throttled = scan_until_large_prime_match();
        if (i + 1 < threshold) {
            assert(!throttled);
        }
    }
    assert(throttled);
    assert(context.skipped_dependent_relation_count() >= threshold);
    assert(context.build_factor_base(sflint::FmpzConstRef(bound)));
    assert(silex::detail::ClassGroupRelationSearchAccess::
                           direct_partial_residue_block_cache_size(context) ==
            0);
    return 0;
}

// A partial relation found by full ideal factorization is keyed by its large
// prime ideal alone.  A later relation with the same large prime must pair
// with it even when the stored prime records different residue data for the
// same ideal, as two factorizations may.  x^3 - 12 has alpha^2 / 2 integral,
// so its maximal order is not Z[alpha] and the direct residue-key route is
// unsupported; both relations take the full-factorization route.
int test_large_prime_match_compares_prime_ideals_cubic() {
    using SearchAccess = silex::detail::ClassGroupRelationSearchAccess;
    silex::NumberField field = cubic_field(0, -12);
    silex::Order equation_order;
    silex::Order maximal_order(field);
    equation_order = silex::test::equation_order(field);
    assert(maximal_order.maximal_order(equation_order));
    assert(maximal_order.is_maximal());
    assert(!maximal_order.is_equation_order());

    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 10));
    silex::ClassGroupContext context(maximal_order);
    assert(context.build_factor_base(sflint::FmpzConstRef(bound)));

    // Find a generator stored as a full-factorization partial relation.
    sflint::FmpzMat coordinates(1, maximal_order.degree());
    silex::OrderElement order_element(maximal_order);
    silex::Element element(field);
    silex::Element first(field);
    std::size_t stored_index = 0;
    bool found = false;
    for (slong a = -6; a <= 6 && !found; ++a) {
        for (slong b = -6; b <= 6 && !found; ++b) {
            for (slong c = 1; c <= 6 && !found; ++c) {
                const std::vector<silex::detail::PartialRelationEntry>*
                        before = SearchAccess::partial_relations(context);
                const std::size_t size_before =
                        before == nullptr ? 0 : before->size();
                bool partial_throttle_exit = false;
                sflint::fmpz_mat_zero(sflint::FmpzMatRef(coordinates));
                sflint::fmpz_set_si(sflint::fmpz_mat_entry(coordinates, 0, 0),
                                    a);
                sflint::fmpz_set_si(sflint::fmpz_mat_entry(coordinates, 0, 1),
                                    b);
                sflint::fmpz_set_si(sflint::fmpz_mat_entry(coordinates, 0, 2),
                                    c);
                assert(order_element.set_coordinates(
                        sflint::FmpzMatConstRef(coordinates)));
                assert(order_element.get_element(element));
                assert(context.try_append_generator_relation(
                        partial_throttle_exit, element,
                        silex::ClassGroupRelationSource::Search));
                assert(!partial_throttle_exit);
                const std::vector<silex::detail::PartialRelationEntry>*
                        after = SearchAccess::partial_relations(context);
                if (after != nullptr && after->size() == size_before + 1 &&
                    !after->back().has_residue_key &&
                    after->back().prime.has_prime_data()) {
                    stored_index = after->size() - 1;
                    assert(first.set(after->back().generator));
                    found = true;
                }
            }
        }
    }
    assert(found);

    // Give the stored prime a different, equally valid residue polynomial
    // (the constant term shifted by p): the same prime ideal, structurally
    // different data.
    std::vector<silex::detail::PartialRelationEntry>* partials =
            SearchAccess::partial_relations(context);
    assert(partials != nullptr);
    silex::PrimeIdeal& stored_prime = (*partials)[stored_index].prime;
    silex::PrimeIdeal original(maximal_order);
    assert(original.set(stored_prime));
    sflint::Fmpz p;
    sflint::FmpzPoly residue;
    assert(stored_prime.rational_prime(sflint::FmpzRef(p)));
    assert(stored_prime.residue_polynomial(sflint::FmpzPolyRef(residue)));
    sflint::Fmpz constant;
    fmpz_poly_get_coeff_fmpz(constant.raw(), residue.raw(), 0);
    fmpz_add(constant.raw(), constant.raw(), p.raw());
    fmpz_poly_set_coeff_fmpz(residue.raw(), 0, constant.raw());
    assert(silex::detail::TestHookAccess::set_alpha_residue_polynomial(
            stored_prime, sflint::FmpzPolyConstRef(residue)));
    assert(!stored_prime.equal(original));
    silex::Ideal stored_ideal(maximal_order);
    silex::Ideal original_ideal(maximal_order);
    assert(stored_prime.get_ideal(stored_ideal));
    assert(original.get_ideal(original_ideal));
    assert(stored_ideal.equal(original_ideal));

    // 2 * first has the same single large prime (the primes over 2 have
    // norm at most 8 and lie in the base), so it pairs with the stored
    // relation, which is then consumed rather than joined by a second one.
    silex::Element two(field);
    silex::Element second(field);
    assert(two.set_si(2));
    assert(second.multiply(first, two));
    const std::size_t size_before = partials->size();
    const slong matches_before = context.relation_source_count(
            silex::ClassGroupRelationSource::LargePrimeMatch);
    const slong skipped_before = context.skipped_dependent_relation_count();
    bool partial_throttle_exit = false;
    assert(context.try_append_generator_relation(
            partial_throttle_exit, second,
            silex::ClassGroupRelationSource::Search));
    partials = SearchAccess::partial_relations(context);
    assert(partials != nullptr);
    assert(partials->size() + 1 == size_before);
    assert(context.relation_source_count(
                   silex::ClassGroupRelationSource::LargePrimeMatch) +
                   context.skipped_dependent_relation_count() >
           matches_before + skipped_before);
    assert(context_relation_rows_match_exact_generators(context));
    return 0;
}

// On an order other than the equation order, a partial relation whose
// leftover norm is a single rational prime q is stored with its large prime
// deferred: q and the generator's coordinates, no prime ideal.  A later
// partial above the same q pairs with it as the eager prime would: by the
// two primes' root keys, or, with `force_build` (the stored key made
// unavailable), by building both primes.  x^3 - 12 is the field of the test
// above.
int test_deferred_large_prime_match_cubic(bool force_build) {
    using SearchAccess = silex::detail::ClassGroupRelationSearchAccess;
    silex::NumberField field = cubic_field(0, -12);
    silex::Order equation_order;
    silex::Order maximal_order(field);
    equation_order = silex::test::equation_order(field);
    assert(maximal_order.maximal_order(equation_order));
    assert(!maximal_order.is_equation_order());

    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 10));
    silex::ClassGroupContext context(maximal_order);
    assert(context.build_factor_base(sflint::FmpzConstRef(bound)));
    const silex::FactorBase* base = context.factor_base();
    assert(base != nullptr);

    sflint::FmpzMat coordinates(1, maximal_order.degree());
    silex::OrderElement order_element(maximal_order);
    silex::Element element(field);
    sflint::Fmpq norm;
    auto append = [&](bool& throttle) {
        assert(order_element.set_coordinates(
                sflint::FmpzMatConstRef(coordinates)));
        assert(order_element.get_element(element));
        assert(element.norm(sflint::FmpqRef(norm)));
        assert(SearchAccess::try_append_integral_generator_relation(
                context, throttle, element,
                sflint::FmpzMatConstRef(coordinates),
                sflint::FmpqConstRef(norm), nullptr,
                silex::ClassGroupRelationSource::Search));
    };

    // Find a generator stored with a deferred large prime.
    sflint::FmpzMat first_coordinates(1, maximal_order.degree());
    sflint::Fmpz q;
    bool found = false;
    for (slong a = -6; a <= 6 && !found; ++a) {
        for (slong b = -6; b <= 6 && !found; ++b) {
            for (slong c = 1; c <= 6 && !found; ++c) {
                const std::vector<silex::detail::PartialRelationEntry>*
                        before = SearchAccess::partial_relations(context);
                const std::size_t size_before =
                        before == nullptr ? 0 : before->size();
                sflint::fmpz_mat_zero(sflint::FmpzMatRef(coordinates));
                sflint::fmpz_set_si(sflint::fmpz_mat_entry(coordinates, 0, 0),
                                    a);
                sflint::fmpz_set_si(sflint::fmpz_mat_entry(coordinates, 0, 1),
                                    b);
                sflint::fmpz_set_si(sflint::fmpz_mat_entry(coordinates, 0, 2),
                                    c);
                bool throttle = false;
                append(throttle);
                assert(!throttle);
                const std::vector<silex::detail::PartialRelationEntry>*
                        after = SearchAccess::partial_relations(context);
                if (after != nullptr && after->size() == size_before + 1 &&
                    after->back().has_deferred_prime) {
                    const silex::detail::PartialRelationEntry& entry =
                            after->back();
                    assert(!entry.has_residue_key);
                    assert(!entry.prime.has_prime_data());
                    assert(fmpz_cmp_si(entry.rational_prime.raw(), 10) > 0);
                    fmpz_set(q.raw(), entry.rational_prime.raw());
                    sflint::fmpz_mat_set(
                            sflint::FmpzMatRef(first_coordinates),
                            sflint::FmpzMatConstRef(coordinates));
                    found = true;
                }
            }
        }
    }
    assert(found);

    // The eager search assigns the same large prime above q, of degree 1.
    sflint::FmpzMat row(1, base->length());
    silex::PrimeIdeal eager(maximal_order);
    silex::PrimeIdeal deferred(maximal_order);
    silex::detail::OneLargePrimeFactorStatus status =
            silex::detail::OneLargePrimeFactorStatus::no_candidate;
    silex::detail::OneLargePrimeDeferral deferral;
    assert(order_element.set_coordinates(
            sflint::FmpzMatConstRef(first_coordinates)));
    assert(order_element.get_element(element));
    assert(element.norm(sflint::FmpqRef(norm)));
    assert(silex::detail::order_element_factor_over_base_with_one_large_prime(
            status, sflint::FmpzMatRef(row), eager, order_element,
            sflint::FmpqConstRef(norm), *base));
    assert(status == silex::detail::OneLargePrimeFactorStatus::found);
    assert(silex::detail::order_element_factor_over_base_with_one_large_prime(
            status, sflint::FmpzMatRef(row), deferred, order_element,
            sflint::FmpqConstRef(norm), *base, nullptr, &deferral));
    assert(status == silex::detail::OneLargePrimeFactorStatus::found_deferred);
    assert(fmpz_equal(deferral.rational_prime.raw(), q.raw()));
    assert(silex::detail::order_element_deferred_large_prime(
            deferred, order_element,
            sflint::FmpzConstRef(deferral.rational_prime),
            deferral.norm_valuation, *base));
    assert(deferred.equal(eager));
    assert(deferred.residue_degree() == 1);

    // 2 * first has the same single large prime (the primes over 2 lie in
    // the base), so it is deferred too and pairs with the stored relation,
    // which is consumed.
    std::vector<silex::detail::PartialRelationEntry>* partials =
            SearchAccess::partial_relations(context);
    assert(partials != nullptr);
    assert(partials->back().deferred_root_state ==
           silex::detail::DeferredRootKey::unknown);
    if (force_build) {
        partials->back().deferred_root_state =
                silex::detail::DeferredRootKey::unavailable;
    }
    const std::size_t size_before = partials->size();
    const slong matches_before = context.relation_source_count(
            silex::ClassGroupRelationSource::LargePrimeMatch);
    const slong skipped_before = context.skipped_dependent_relation_count();
    fmpz_mat_scalar_mul_si(coordinates.raw(), first_coordinates.raw(), 2);
    bool throttle = false;
    append(throttle);
    partials = SearchAccess::partial_relations(context);
    assert(partials != nullptr);
    assert(partials->size() + 1 == size_before);
    assert(context.relation_source_count(
                   silex::ClassGroupRelationSource::LargePrimeMatch) +
                   context.skipped_dependent_relation_count() >
           matches_before + skipped_before);
    assert(context_relation_rows_match_exact_generators(context));
    return 0;
}

// Two deferred partials above the same split rational prime q but over
// different degree-one primes must not pair: the match compares the large
// primes, not q alone.  It compares their distinct root keys and builds
// neither prime; with `force_build` (the stored key made unavailable) it
// builds both and compares the ideals.  x^3 - 12 is the field of the test
// above; 13 splits in it.
int test_deferred_large_prime_distinct_primes_cubic(bool force_build) {
    using SearchAccess = silex::detail::ClassGroupRelationSearchAccess;
    silex::NumberField field = cubic_field(0, -12);
    silex::Order equation_order;
    silex::Order maximal_order(field);
    equation_order = silex::test::equation_order(field);
    assert(maximal_order.maximal_order(equation_order));
    assert(!maximal_order.is_equation_order());

    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 10));
    silex::ClassGroupContext context(maximal_order);
    assert(context.build_factor_base(sflint::FmpzConstRef(bound)));
    const silex::FactorBase* base = context.factor_base();
    assert(base != nullptr);

    sflint::FmpzMat coordinates(1, maximal_order.degree());
    sflint::FmpzMat first_coordinates(1, maximal_order.degree());
    sflint::FmpzMat second_coordinates(1, maximal_order.degree());
    silex::OrderElement order_element(maximal_order);
    silex::Element element(field);
    sflint::Fmpq norm;
    sflint::FmpzMat row(1, base->length());
    silex::PrimeIdeal prime(maximal_order);
    silex::Ideal first_ideal(maximal_order);
    silex::Ideal ideal(maximal_order);
    silex::detail::OneLargePrimeFactorStatus status =
            silex::detail::OneLargePrimeFactorStatus::no_candidate;
    silex::detail::OneLargePrimeDeferral deferral;

    // Find two generators whose single large prime is deferred, lies above
    // q = 13, and differs between them.
    bool have_first = false;
    bool have_second = false;
    for (slong a = -12; a <= 12 && !have_second; ++a) {
        for (slong b = -12; b <= 12 && !have_second; ++b) {
            for (slong c = 1; c <= 12 && !have_second; ++c) {
                sflint::fmpz_mat_zero(sflint::FmpzMatRef(coordinates));
                sflint::fmpz_set_si(sflint::fmpz_mat_entry(coordinates, 0, 0),
                                    a);
                sflint::fmpz_set_si(sflint::fmpz_mat_entry(coordinates, 0, 1),
                                    b);
                sflint::fmpz_set_si(sflint::fmpz_mat_entry(coordinates, 0, 2),
                                    c);
                assert(order_element.set_coordinates(
                        sflint::FmpzMatConstRef(coordinates)));
                assert(order_element.get_element(element));
                assert(element.norm(sflint::FmpqRef(norm)));
                if (!silex::detail::
                            order_element_factor_over_base_with_one_large_prime(
                                    status, sflint::FmpzMatRef(row), prime,
                                    order_element, sflint::FmpqConstRef(norm),
                                    *base, nullptr, &deferral) ||
                    status != silex::detail::OneLargePrimeFactorStatus::
                                      found_deferred ||
                    fmpz_cmp_si(deferral.rational_prime.raw(), 13) != 0) {
                    continue;
                }
                assert(silex::detail::order_element_deferred_large_prime(
                        prime, order_element,
                        sflint::FmpzConstRef(deferral.rational_prime),
                        deferral.norm_valuation, *base));
                assert(prime.get_ideal(ideal));
                if (!have_first) {
                    assert(prime.get_ideal(first_ideal));
                    sflint::fmpz_mat_set(
                            sflint::FmpzMatRef(first_coordinates),
                            sflint::FmpzMatConstRef(coordinates));
                    have_first = true;
                } else if (!ideal.equal(first_ideal)) {
                    sflint::fmpz_mat_set(
                            sflint::FmpzMatRef(second_coordinates),
                            sflint::FmpzMatConstRef(coordinates));
                    have_second = true;
                }
            }
        }
    }
    assert(have_first);
    assert(have_second);

    auto append = [&](const sflint::FmpzMat& coords) {
        assert(order_element.set_coordinates(
                sflint::FmpzMatConstRef(coords)));
        assert(order_element.get_element(element));
        assert(element.norm(sflint::FmpqRef(norm)));
        bool throttle = false;
        assert(SearchAccess::try_append_integral_generator_relation(
                context, throttle, element, sflint::FmpzMatConstRef(coords),
                sflint::FmpqConstRef(norm), nullptr,
                silex::ClassGroupRelationSource::Search));
        assert(!throttle);
    };
    append(first_coordinates);
    std::vector<silex::detail::PartialRelationEntry>* partials =
            SearchAccess::partial_relations(context);
    assert(partials != nullptr);
    assert(partials->size() == 1);
    assert((*partials)[0].deferred_root_state ==
           silex::detail::DeferredRootKey::unknown);
    if (force_build) {
        (*partials)[0].deferred_root_state =
                silex::detail::DeferredRootKey::unavailable;
    }
    const slong matches_before = context.relation_source_count(
            silex::ClassGroupRelationSource::LargePrimeMatch);
    const slong skipped_before = context.skipped_dependent_relation_count();
    append(second_coordinates);
    partials = SearchAccess::partial_relations(context);
    assert(partials != nullptr);
    assert(partials->size() == 2);
    assert(context.relation_source_count(
                   silex::ClassGroupRelationSource::LargePrimeMatch) ==
           matches_before);
    assert(context.skipped_dependent_relation_count() == skipped_before);
    const silex::detail::PartialRelationEntry& first = (*partials)[0];
    const silex::detail::PartialRelationEntry& second = (*partials)[1];
    if (force_build) {
        // Both primes were built; the incoming one keeps the key computed
        // before its build.
        assert(!first.has_deferred_prime && first.prime.has_prime_data());
        assert(!second.has_deferred_prime && second.prime.has_prime_data());
        assert(first.deferred_root_state ==
               silex::detail::DeferredRootKey::unavailable);
        assert(second.deferred_root_state ==
               silex::detail::DeferredRootKey::found);
        assert(!silex::detail::PrimeIdealAccess::same_prime_ideal(
                first.prime, second.prime));
    } else {
        assert(first.has_deferred_prime && !first.prime.has_prime_data());
        assert(second.has_deferred_prime && !second.prime.has_prime_data());
        assert(first.deferred_root_state ==
               silex::detail::DeferredRootKey::found);
        assert(second.deferred_root_state ==
               silex::detail::DeferredRootKey::found);
        assert(fmpz_equal(first.deferred_root.raw(),
                          second.deferred_root.raw()) == 0);
    }
    return 0;
}

// The exact-valuation branch of the direct large-prime partial-relation
// row reuses the p-adic valuation of the element norm.  Its rows must match
// the per-prime element valuations of the public PrimeIdeal::valuation
// (which recomputes the norm), with the principal-ideal valuation as its
// fallback, whether or not the norm and coordinates are supplied, and
// whether the residue test runs word-size (nmod) or multi-limb (fmpz_mod).
int test_direct_partial_row_exact_valuation_cubic() {
    silex::NumberField field = cubic_field(-6, -10);
    silex::Order equation_order;
    silex::Order maximal_order(field);
    equation_order = silex::test::equation_order(field);
    assert(maximal_order.maximal_order(equation_order));
    assert(maximal_order.is_maximal());

    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 30));
    silex::ClassGroupContext context(maximal_order);
    assert(context.build_factor_base(sflint::FmpzConstRef(bound)));
    const silex::FactorBase* base = context.factor_base();
    assert(base != nullptr);

    sflint::FmpzMat coordinates(1, maximal_order.degree());
    silex::OrderElement order_element(maximal_order);
    silex::Element element(field);
    sflint::Fmpq norm;
    sflint::FmpzMat row(0, 0);
    sflint::FmpzMat known_row(0, 0);
    sflint::FmpzMat multi_limb_row(0, 0);
    sflint::Fmpz large_prime;
    sflint::Fmpz known_large_prime;
    sflint::Fmpz multi_limb_large_prime;
    sflint::Fmpz leftover;
    sflint::Fmpz block_prime;
    sflint::Fmpz large_prime_bound;
    sflint::fmpz_mul(sflint::FmpzRef(large_prime_bound),
                     sflint::FmpzConstRef(bound), sflint::FmpzConstRef(bound));
    slong found = 0;
    slong exact_entries = 0;
    for (slong a = -8; a <= 8; ++a) {
        for (slong b = -8; b <= 8; ++b) {
            for (slong c = -8; c <= 8; ++c) {
                if (a == 0 && b == 0 && c == 0) {
                    continue;
                }
                sflint::fmpz_mat_zero(sflint::FmpzMatRef(coordinates));
                sflint::fmpz_set_si(
                        sflint::fmpz_mat_entry(coordinates, 0, 0), a);
                sflint::fmpz_set_si(
                        sflint::fmpz_mat_entry(coordinates, 0, 1), b);
                sflint::fmpz_set_si(
                        sflint::fmpz_mat_entry(coordinates, 0, 2), c);
                assert(order_element.set_coordinates(
                        sflint::FmpzMatConstRef(coordinates)));
                assert(order_element.get_element(element));
                const bool have_row = silex::detail::TestHookAccess::
                        direct_partial_relation_row(
                                row, large_prime, element, *base,
                                sflint::FmpzConstRef(bound));
                assert(element.norm(sflint::FmpqRef(norm)));
                const bool have_known_row = silex::detail::TestHookAccess::
                        direct_partial_relation_row(
                                known_row, known_large_prime, element,
                                *base, sflint::FmpzConstRef(bound),
                                norm.raw(), coordinates.raw());
                assert(have_row == have_known_row);
                const bool have_multi_limb_row = silex::detail::TestHookAccess::
                        direct_partial_relation_row(
                                multi_limb_row, multi_limb_large_prime,
                                element, *base, sflint::FmpzConstRef(bound),
                                nullptr, nullptr, false);
                assert(have_row == have_multi_limb_row);

                // The row exists exactly when the norm is a factor-base
                // smooth part times one prime at most bound^2 (the
                // single large prime of reference Rel_add.jl).
                sflint::fmpz_abs(sflint::FmpzRef(leftover),
                                 sflint::fmpq_num_ref(
                                         sflint::FmpqConstRef(norm)));
                for (slong block = 0;
                     block < base->rational_prime_block_count(); ++block) {
                    slong block_length = 0;
                    assert(base->rational_prime_block_data(
                            sflint::FmpzRef(block_prime), block_length,
                            block));
                    while (!sflint::fmpz_is_zero(
                                   sflint::FmpzConstRef(leftover)) &&
                           sflint::fmpz_divisible(
                                   sflint::FmpzConstRef(leftover),
                                   sflint::FmpzConstRef(block_prime))) {
                        sflint::fmpz_divexact(
                                sflint::FmpzRef(leftover),
                                sflint::FmpzConstRef(leftover),
                                sflint::FmpzConstRef(block_prime));
                    }
                }
                const bool expect_row =
                        sflint::fmpz_cmp(sflint::FmpzConstRef(leftover),
                                         sflint::FmpzConstRef(
                                                 large_prime_bound)) <= 0 &&
                        sflint::fmpz_is_prime(
                                sflint::FmpzConstRef(leftover));
                assert(have_row == expect_row);
                if (!have_row) {
                    continue;
                }
                ++found;
                assert(sflint::fmpz_mat_equal(
                        sflint::FmpzMatConstRef(row),
                        sflint::FmpzMatConstRef(known_row)));
                assert(sflint::fmpz_equal(
                        sflint::FmpzConstRef(large_prime),
                        sflint::FmpzConstRef(known_large_prime)));
                assert(sflint::fmpz_mat_equal(
                        sflint::FmpzMatConstRef(row),
                        sflint::FmpzMatConstRef(multi_limb_row)));
                assert(sflint::fmpz_equal(
                        sflint::FmpzConstRef(large_prime),
                        sflint::FmpzConstRef(multi_limb_large_prime)));
                assert(sflint::fmpz_equal(
                        sflint::FmpzConstRef(large_prime),
                        sflint::FmpzConstRef(leftover)));
                assert(sflint::fmpz_mat_ncols(row) == base->length());

                silex::Ideal principal(maximal_order);
                bool have_principal = false;
                for (slong i = 0; i < base->length(); ++i) {
                    const silex::PrimeIdeal* prime = base->prime_at(i);
                    assert(prime != nullptr);
                    slong valuation = -1;
                    if (!prime->valuation(valuation, order_element)) {
                        if (!have_principal) {
                            assert(principal.set_principal(order_element));
                            have_principal = true;
                        }
                        assert(prime->valuation(valuation, principal));
                    }
                    assert(sflint::fmpz_equal_si(
                            sflint::fmpz_mat_entry(row, 0, i), valuation));
                    if (valuation >= 2) {
                        // The residue-degree shortcut writes only 0 or 1.
                        ++exact_entries;
                    }
                }
            }
        }
    }
    assert(found > 0);
    assert(exact_entries > 0);
    return 0;
}

// The last residue hit's valuation over a rational prime p is deduced from
// the p-adic valuation of the norm when the factor-base block holds every
// prime above p (sum of e*f over the block equals the degree), and computed
// otherwise.  Rows with and without the deduction must agree with each
// other and with PrimeIdeal::valuation, over a complete base and over a
// norm-bounded base whose blocks can miss primes above p.  An element
// divisible by a missing prime must still be rejected: there the deduction
// would wrongly charge the missing prime's share of the norm to the hit.
int test_direct_partial_row_deduced_last_valuation() {
    silex::NumberField field = cubic_field(-6, -10);
    silex::Order equation_order;
    silex::Order maximal_order(field);
    equation_order = silex::test::equation_order(field);
    assert(maximal_order.maximal_order(equation_order));
    assert(maximal_order.is_maximal());
    const slong degree = maximal_order.degree();

    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 30));
    silex::ClassGroupContext context(maximal_order);
    assert(context.build_factor_base(sflint::FmpzConstRef(bound)));
    assert(context.factor_base() != nullptr);
    silex::FactorBase norm_bounded(maximal_order);
    assert(norm_bounded.build_prime_ideal_norm_bounded(
            sflint::FmpzConstRef(bound)));
    const silex::FactorBase* bases[2] = {context.factor_base(),
                                         &norm_bounded};

    auto block_covers_p = [degree](const silex::FactorBase& base,
                                   slong block) noexcept {
        sflint::Fmpz p;
        slong length = 0;
        assert(base.rational_prime_block_data(sflint::FmpzRef(p), length,
                                              block));
        slong covered = 0;
        for (slong offset = 0; offset < length; ++offset) {
            slong index = -1;
            assert(base.rational_prime_block_index(index, block, offset));
            const silex::PrimeIdeal* prime = base.prime_at(index);
            assert(prime != nullptr);
            covered += prime->ramification_index() * prime->residue_degree();
        }
        return covered == degree;
    };

    sflint::FmpzMat coordinates(1, degree);
    silex::OrderElement order_element(maximal_order);
    silex::Element element(field);
    sflint::FmpzMat row(0, 0);
    sflint::FmpzMat computed_row(0, 0);
    sflint::Fmpz large_prime;
    sflint::Fmpz computed_large_prime;
    slong deduced_total[2] = {0, 0};
    slong found_total[2] = {0, 0};
    auto check_element = [&](const silex::FactorBase& base,
                             slong& deduced_count) noexcept {
        assert(order_element.set_coordinates(
                sflint::FmpzMatConstRef(coordinates)));
        assert(order_element.get_element(element));
        slong deduced = 0;
        const bool have_row = silex::detail::TestHookAccess::
                direct_partial_relation_row(
                        row, large_prime, element, base,
                        sflint::FmpzConstRef(bound), nullptr, nullptr, true,
                        true, &deduced);
        slong computed_deduced = 0;
        const bool have_computed_row = silex::detail::TestHookAccess::
                direct_partial_relation_row(
                        computed_row, computed_large_prime, element, base,
                        sflint::FmpzConstRef(bound), nullptr, nullptr, true,
                        false, &computed_deduced);
        assert(computed_deduced == 0);
        assert(have_row == have_computed_row);
        deduced_count += deduced;
        if (!have_row) {
            return false;
        }
        assert(sflint::fmpz_mat_equal(sflint::FmpzMatConstRef(row),
                                      sflint::FmpzMatConstRef(computed_row)));
        assert(sflint::fmpz_equal(sflint::FmpzConstRef(large_prime),
                                  sflint::FmpzConstRef(computed_large_prime)));
        silex::Ideal principal(maximal_order);
        assert(principal.set_principal(order_element));
        for (slong i = 0; i < base.length(); ++i) {
            const silex::PrimeIdeal* prime = base.prime_at(i);
            assert(prime != nullptr);
            slong valuation = -1;
            assert(prime->valuation(valuation, principal));
            assert(sflint::fmpz_equal_si(sflint::fmpz_mat_entry(row, 0, i),
                                         valuation));
        }
        return true;
    };

    for (slong a = -6; a <= 6; ++a) {
        for (slong b = -6; b <= 6; ++b) {
            for (slong c = -6; c <= 6; ++c) {
                if (a == 0 && b == 0 && c == 0) {
                    continue;
                }
                const slong values[3] = {a, b, c};
                for (std::size_t k = 0; k < 2; ++k) {
                    for (slong j = 0; j < degree; ++j) {
                        sflint::fmpz_set_si(
                                sflint::fmpz_mat_entry(coordinates, 0, j),
                                values[j]);
                    }
                    if (check_element(*bases[k], deduced_total[k])) {
                        ++found_total[k];
                    }
                }
            }
        }
    }
    assert(found_total[0] > 0);
    assert(deduced_total[0] > 0);

    // Fallback: p * beta lies in every prime above p.  When the block of p
    // misses a prime above p, the hits do not account for v_p(N), so the
    // row is rejected and nothing is deduced at p.  `screened` counts the
    // elements that pass the large-prime norm screen, where a deduction at
    // p would have produced a (wrong) row.
    slong incomplete_blocks = 0;
    slong screened = 0;
    sflint::Fmpz p;
    sflint::Fmpq norm;
    sflint::Fmpz leftover;
    sflint::Fmpz block_prime;
    sflint::Fmpz large_prime_bound;
    sflint::fmpz_mul(sflint::FmpzRef(large_prime_bound),
                     sflint::FmpzConstRef(bound), sflint::FmpzConstRef(bound));
    for (slong block = 0; block < norm_bounded.rational_prime_block_count();
         ++block) {
        slong length = 0;
        assert(norm_bounded.rational_prime_block_data(sflint::FmpzRef(p),
                                                      length, block));
        if (length == 0 || block_covers_p(norm_bounded, block)) {
            continue;
        }
        ++incomplete_blocks;
        for (slong a = -4; a <= 4; ++a) {
            for (slong b = -4; b <= 4; ++b) {
                for (slong c = -4; c <= 4; ++c) {
                    if (a == 0 && b == 0 && c == 0) {
                        continue;
                    }
                    const slong values[3] = {a, b, c};
                    for (slong j = 0; j < degree; ++j) {
                        ::fmpz_mul_si(
                                sflint::fmpz_mat_entry(coordinates, 0, j)
                                        .raw(),
                                p.raw(), values[j]);
                    }
                    slong deduced = 0;
                    assert(!check_element(norm_bounded, deduced));
                    assert(element.norm(sflint::FmpqRef(norm)));
                    sflint::fmpz_abs(sflint::FmpzRef(leftover),
                                     sflint::fmpq_num_ref(
                                             sflint::FmpqConstRef(norm)));
                    for (slong other = 0;
                         other < norm_bounded.rational_prime_block_count();
                         ++other) {
                        slong other_length = 0;
                        assert(norm_bounded.rational_prime_block_data(
                                sflint::FmpzRef(block_prime), other_length,
                                other));
                        while (sflint::fmpz_divisible(
                                sflint::FmpzConstRef(leftover),
                                sflint::FmpzConstRef(block_prime))) {
                            sflint::fmpz_divexact(
                                    sflint::FmpzRef(leftover),
                                    sflint::FmpzConstRef(leftover),
                                    sflint::FmpzConstRef(block_prime));
                        }
                    }
                    if (sflint::fmpz_cmp(sflint::FmpzConstRef(leftover),
                                         sflint::FmpzConstRef(
                                                 large_prime_bound)) <= 0 &&
                        sflint::fmpz_is_prime(
                                sflint::FmpzConstRef(leftover))) {
                        ++screened;
                    }
                }
            }
        }
    }
    assert(incomplete_blocks > 0);
    assert(screened > 0);
    return 0;
}

struct SmoothNormPartialCounts {
    slong found = 0;
    slong two_primes = 0;
    slong exponent_not_one = 0;
};

// Checks the smooth-norm partial of the order element with `coordinates`
// against the full factorization of its principal ideal, and counts the
// outcome.  Elements whose norm is a unit or not smooth over the base's
// rational primes are skipped.
void check_smooth_norm_partial(SmoothNormPartialCounts& counts,
                               const silex::NumberField& field,
                               const silex::Order& maximal_order,
                               const silex::FactorBase& base,
                               sflint::FmpzConstRef bound,
                               sflint::FmpzMatConstRef coordinates) noexcept {
    using Outcome = silex::detail::TestHookAccess::SmoothNormOutcome;
    silex::OrderElement order_element(maximal_order);
    silex::Element element(field);
    sflint::Fmpq norm;
    sflint::Fmpz leftover;
    sflint::Fmpz block_prime;
    sflint::FmpzMat row(0, 0);
    sflint::FmpzMat full_row(1, base.length());
    silex::PrimeIdeal prime(maximal_order);
    silex::PrimeIdeal factor_prime(maximal_order);
    silex::PrimeIdeal full_prime(maximal_order);
    assert(order_element.set_coordinates(coordinates));
    assert(order_element.get_element(element));
    assert(element.norm(sflint::FmpqRef(norm)));
    sflint::fmpz_abs(sflint::FmpzRef(leftover),
                     sflint::fmpq_num_ref(sflint::FmpqConstRef(norm)));
    if (sflint::fmpz_cmp_ui(sflint::FmpzConstRef(leftover), 1) <= 0) {
        return;
    }
    for (slong block = 0; block < base.rational_prime_block_count();
         ++block) {
        slong length = 0;
        assert(base.rational_prime_block_data(sflint::FmpzRef(block_prime),
                                              length, block));
        while (length > 0 &&
               sflint::fmpz_divisible(sflint::FmpzConstRef(leftover),
                                      sflint::FmpzConstRef(block_prime))) {
            sflint::fmpz_divexact(sflint::FmpzRef(leftover),
                                  sflint::FmpzConstRef(leftover),
                                  sflint::FmpzConstRef(block_prime));
        }
    }
    if (!sflint::fmpz_is_one(sflint::FmpzConstRef(leftover))) {
        return;
    }

    Outcome outcome = Outcome::fallback;
    assert(silex::detail::TestHookAccess::smooth_norm_partial_row(
            outcome, row, prime, element, base, bound));
    assert(outcome != Outcome::fallback);

    // The full-factorization partial of the relation search.
    silex::Ideal principal(maximal_order);
    assert(principal.set_principal(order_element));
    silex::IdealFactorization factorization(maximal_order);
    assert(factorization.factor(principal));
    sflint::fmpz_mat_zero(sflint::FmpzMatRef(full_row));
    slong outside = 0;
    slong outside_exponent = 0;
    for (slong i = 0; i < factorization.length(); ++i) {
        slong exponent = 0;
        assert(factorization.prime(factor_prime, i));
        assert(factorization.exponent(exponent, i));
        const slong index = base.index(factor_prime);
        if (index >= 0) {
            sflint::fmpz_set_si(sflint::fmpz_mat_entry(full_row, 0, index),
                                exponent);
            continue;
        }
        ++outside;
        outside_exponent = exponent;
        assert(full_prime.set(factor_prime));
    }
    if (outside == 1 && outside_exponent == 1) {
        assert(outcome == Outcome::found);
        assert(sflint::fmpz_mat_equal(sflint::FmpzMatConstRef(row),
                                      sflint::FmpzMatConstRef(full_row)));
        assert(prime.equal(full_prime));
        ++counts.found;
        return;
    }
    assert(outcome == Outcome::discard);
    if (outside > 1) {
        ++counts.two_primes;
    } else if (outside == 1) {
        ++counts.exponent_not_one;
    }
}

// A norm smooth over the factor base's rational primes skips the full
// ideal factorization of the partial relation search: the one rational
// prime whose base-prime valuations leave a norm deficit is decomposed
// alone.  Over a norm-bounded base whose blocks miss primes above p, its
// outcome must be that of the full factorization: a partial relation (the
// same base row and the same prime ideal) exactly when one prime ideal
// outside the base divides the element, with exponent 1, and a discard for
// two such primes or an exponent other than 1.
int test_smooth_norm_partial_matches_full_factorization() {
    silex::NumberField field = cubic_field(-6, -10);
    silex::Order equation_order;
    silex::Order maximal_order(field);
    equation_order = silex::test::equation_order(field);
    assert(maximal_order.maximal_order(equation_order));
    assert(maximal_order.is_maximal());
    const slong degree = maximal_order.degree();

    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 100));
    silex::FactorBase base(maximal_order);
    assert(base.build_prime_ideal_norm_bounded(sflint::FmpzConstRef(bound)));

    sflint::FmpzMat coordinates(1, degree);
    SmoothNormPartialCounts counts;
    auto check_element = [&]() noexcept {
        check_smooth_norm_partial(counts, field, maximal_order, base,
                                  sflint::FmpzConstRef(bound),
                                  sflint::FmpzMatConstRef(coordinates));
    };

    for (slong a = -6; a <= 6; ++a) {
        for (slong b = -6; b <= 6; ++b) {
            for (slong c = -6; c <= 6; ++c) {
                if (a == 0 && b == 0 && c == 0) {
                    continue;
                }
                const slong values[3] = {a, b, c};
                for (slong j = 0; j < degree; ++j) {
                    sflint::fmpz_set_si(
                            sflint::fmpz_mat_entry(coordinates, 0, j),
                            values[j]);
                }
                check_element();
            }
        }
    }
    // Rational integers m: every prime above p | m divides m, so a block
    // missing a prime above p leaves a deficit at each such p.  With bound
    // 100 the blocks of 31 and 37 miss their residue-degree-2 primes, so
    // m = 31 * 37 gives two primes outside the base and m = 31^2 an
    // exponent 2.
    for (slong m = 2; m <= 1200; ++m) {
        sflint::fmpz_mat_zero(sflint::FmpzMatRef(coordinates));
        sflint::fmpz_set_si(sflint::fmpz_mat_entry(coordinates, 0, 0), m);
        check_element();
    }
    assert(counts.found > 0);
    assert(counts.two_primes > 0);
    assert(counts.exponent_not_one > 0);
    return 0;
}

// Two primes outside the base over the same rational prime p.  x^5 - x - 1
// has squarefree discriminant 19 * 151, so its equation order is maximal,
// and 67 and 71 each split as residue degrees (1, 2, 2).  With bound 100
// the block of p holds only the degree-one prime, so alpha = p leaves the
// deficit v_p(N(p)) - 1 = 4 and the first prime outside the base that
// divides p has exponent 1 but residue degree 2: the partial is discarded,
// as the full factorization discards two primes outside the base.
int test_smooth_norm_partial_two_primes_over_one_prime() {
    silex::NumberField field = quintic_field(0, 0, -1, -1);
    silex::Order equation_order;
    silex::Order maximal_order(field);
    equation_order = silex::test::equation_order(field);
    assert(maximal_order.maximal_order(equation_order));
    assert(maximal_order.is_maximal());

    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 100));
    silex::FactorBase base(maximal_order);
    assert(base.build_prime_ideal_norm_bounded(sflint::FmpzConstRef(bound)));

    sflint::FmpzMat coordinates(1, maximal_order.degree());
    SmoothNormPartialCounts counts;
    const slong primes[2] = {67, 71};
    for (slong p : primes) {
        sflint::fmpz_mat_zero(sflint::FmpzMatRef(coordinates));
        sflint::fmpz_set_si(sflint::fmpz_mat_entry(coordinates, 0, 0), p);
        check_smooth_norm_partial(counts, field, maximal_order, base,
                                  sflint::FmpzConstRef(bound),
                                  sflint::FmpzMatConstRef(coordinates));
    }
    assert(counts.found == 0);
    assert(counts.two_primes == 2);
    assert(counts.exponent_not_one == 0);
    return 0;
}

int test_compute_candidate_post_finite_refinement_cubic() {
    silex::NumberField field = cubic_field(-4, -7);
    silex::Order equation_order;
    silex::Order maximal_order(field);
    equation_order = silex::test::equation_order(field);
    assert(maximal_order.maximal_order(equation_order));
    assert(maximal_order.is_maximal());

    sflint::Fmpz bound;
    assert(silex::factor_base_class_group_bound(
            sflint::FmpzRef(bound), maximal_order));

    silex::ClassGroupCandidateOptions options;
    options.max_candidates = 5000;
    options.max_relations = 500;

    silex::ClassGroupContext baseline;
    assert(baseline.compute_candidate(maximal_order,
                                      sflint::FmpzConstRef(bound), options));
    assert(baseline.has_presentation());

    sflint::Fmpz baseline_order;
    assert(baseline.order(sflint::FmpzRef(baseline_order)));
    assert(sflint::fmpz_equal_si(baseline_order, 1));

    silex::ClassGroupContext refined;
    assert(refined.compute_candidate(maximal_order,
                                     sflint::FmpzConstRef(bound), options));
    assert(refined.has_presentation());
    assert(refined.relation_count() >= baseline.relation_count());
    assert(refined.relation_source_count(
                   silex::ClassGroupRelationSource::RandomProduct) >=
           baseline.relation_source_count(
                   silex::ClassGroupRelationSource::RandomProduct));

    sflint::Fmpz order_out;
    assert(refined.order(sflint::FmpzRef(order_out)));
    assert(sflint::fmpz_sgn(sflint::FmpzConstRef(order_out)) > 0);

    return 0;
}

int test_try_certify_with_units_zeta_quadratic() {
    silex::NumberField field = quadratic_field(-47);
    silex::Order equation;
    silex::Order maximal(field);
    equation = silex::test::equation_order(field);
    assert(maximal.maximal_order(equation));

    silex::ClassGroupCandidateOptions options;
    options.max_candidates = 512;
    options.max_relations = 64;
    sflint::Fmpz bound;
    assert(class_group_bound_at_least_two(bound, maximal));

    silex::ClassGroupContext context;
    assert(context.compute_candidate(maximal, sflint::FmpzConstRef(bound),
                                     options));
    assert(context.certification_status() ==
           silex::CertificationMode::unknown);
    assert(context.analytic_class_regulator_status() ==
           silex::ProofState::not_checked);
    sflint::Fmpz order_out;
    assert(context.order(sflint::FmpzRef(order_out)));
    assert(sflint::fmpz_equal_si(order_out, 5));

    silex::OrderUnitGroup units;
    assert(units.compute(maximal));
    assert(units.certification_status() == silex::CertificationMode::proven);
    assert(context.try_certify_with_units(
            units, silex::CertificationMode::proven, 192));
    assert(context.certification_status() ==
           silex::CertificationMode::proven);
    assert(context.factor_base_generation_checked_status() ==
           silex::ProofState::verified);
    assert(context.analytic_class_regulator_status() ==
           silex::ProofState::verified);
    // Index one against the unconditional L(1, chi) hR proves saturation
    // at every prime, with no ell-local records kept.
    assert(context.relation_saturation_status() ==
           silex::ProofState::verified);
    assert(context.relation_saturation_record_count() == 0);
    assert(context.unit_proof_status() == silex::ProofState::verified);
    assert(context.regulator_proof_status() == silex::ProofState::verified);
    assert(context.order(sflint::FmpzRef(order_out)));
    assert(sflint::fmpz_equal_si(order_out, 5));

    return 0;
}

int test_compute_candidate_relation_kernel_target_quadratic() {
    silex::NumberField field = quadratic_field(2);
    silex::Order equation_order;
    silex::Order maximal_order(field);
    equation_order = silex::test::equation_order(field);
    assert(maximal_order.maximal_order(equation_order));
    assert(maximal_order.is_maximal());

    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 2));

    silex::ClassGroupCandidateOptions options;
    options.max_candidates = 256;
    options.max_relations = 32;

    silex::ClassGroupContext context;
    assert(context.compute_candidate(maximal_order,
                                     sflint::FmpzConstRef(bound), options));
    assert(context.has_presentation());
    assert(context.relation_kernel_unit_count() >= 6);
    assert(context.relation_count() >=
           context.generator_count() + 6);

    sflint::Fmpz order_out;
    assert(context.order(sflint::FmpzRef(order_out)));
    assert(sflint::fmpz_equal_si(order_out, 1));

    silex::FactoredElement unit(*maximal_order.parent());
    assert(context.relation_kernel_unit(unit, 0));

    return 0;
}

int test_compute_candidate_relation_kernel_target_shifted_quadratic() {
    silex::NumberField field = shifted_quadratic_field(-3, 1);
    silex::Order equation_order;
    silex::Order maximal_order(field);
    equation_order = silex::test::equation_order(field);
    assert(maximal_order.maximal_order(equation_order));
    assert(maximal_order.is_maximal());

    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 2));

    silex::ClassGroupCandidateOptions options;
    options.max_candidates = 256;
    options.max_relations = 32;

    silex::ClassGroupContext context;
    assert(context.compute_candidate(maximal_order,
                                     sflint::FmpzConstRef(bound), options));
    assert(context.has_presentation());
    assert(context.relation_kernel_unit_count() >= 6);
    assert(context.relation_count() >=
           context.generator_count() + 6);
    assert(context.relation_source_count(
                   silex::ClassGroupRelationSource::Search) ==
           context.relation_count());

    sflint::Fmpz order_out;
    assert(context.order(sflint::FmpzRef(order_out)));
    assert(sflint::fmpz_equal_si(order_out, 1));

    return 0;
}

int test_compute_candidate_relation_kernel_target_quintic() {
    silex::NumberField field = quintic_field(0, 0, -1, -1);
    silex::Order equation_order;
    silex::Order maximal_order(field);
    equation_order = silex::test::equation_order(field);
    assert(maximal_order.maximal_order(equation_order));
    assert(maximal_order.is_maximal());

    sflint::Fmpz bound;
    assert(silex::factor_base_class_group_bound(
            sflint::FmpzRef(bound), maximal_order));

    silex::ClassGroupCandidateOptions options;
    options.max_candidates = 5000;
    options.max_relations = 500;

    silex::ClassGroupContext context;
    assert(context.compute_candidate(maximal_order,
                                     sflint::FmpzConstRef(bound), options));
    assert(context.has_presentation());
    assert(context.relation_kernel_unit_count() >= 2);
    assert(context.certification_status() ==
           silex::CertificationMode::unknown);
    assert(context.relation_saturation_status() ==
           silex::ProofState::not_checked);

    sflint::Fmpz order_out;
    assert(context.order(sflint::FmpzRef(order_out)));
    assert(sflint::fmpz_equal_si(order_out, 1));

    return 0;
}

int test_relation_saturation_proof_with_units_degree_one() {
    silex::NumberField field = degree_one_field();
    silex::Order order;
    order = silex::test::equation_order(field);

    silex::ClassGroupContext context(order);
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 2));
    assert(context.build_factor_base(sflint::FmpzConstRef(bound)));

    const silex::FactorBase* base = context.factor_base();
    assert(base != nullptr);
    silex::Relation relation(*base);
    silex::Element alpha(field);
    assert(alpha.set_si(-2));
    assert(relation.set_generator(alpha));
    assert(context.append_relation(relation));
    assert(context.publish_presentation());
    assert(context.has_presentation());
    assert(context.invariant_count() == 0);

    silex::OrderUnitGroup units;
    assert(units.compute(order));
    assert(units.certification_status() == silex::CertificationMode::proven);
    assert(units.free_rank() == 0);

    sflint::Fmpz ell;
    sflint::Fmpz aux_bound;
    assert(set_fmpz_si(ell, 2));
    assert(set_fmpz_si(aux_bound, 31));
    assert(!context.try_prove_relation_saturation_with_units(
            units, sflint::FmpzConstRef(ell),
            sflint::FmpzConstRef(aux_bound)));
    assert(context.relation_saturation_status() ==
           silex::ProofState::not_checked);
    assert(context.relation_saturation_record_count() == 0);

    sflint::Fmpz required_bound;
    assert(context.factor_base_generation_bound(sflint::FmpzRef(required_bound)));
    assert(context.check_factor_base_generation_bound(
            sflint::FmpzConstRef(required_bound)));
    assert(context.try_certify_with_units(
            units, silex::CertificationMode::unknown, 80));
    assert(context.unit_proof_status() == silex::ProofState::verified);
    assert(context.regulator_proof_status() == silex::ProofState::verified);

    // A failed ell-local proof leaves the certification metadata unchanged.
    assert(set_fmpz_si(aux_bound, 2));
    assert(!context.try_prove_relation_saturation_with_units(
            units, sflint::FmpzConstRef(ell),
            sflint::FmpzConstRef(aux_bound)));
    assert(context.relation_saturation_status() ==
           silex::ProofState::not_checked);
    assert(context.relation_saturation_record_count() == 0);
    assert(context.unit_proof_status() == silex::ProofState::verified);
    assert(context.regulator_proof_status() == silex::ProofState::verified);

    assert(set_fmpz_si(aux_bound, 31));
    assert(context.try_prove_relation_saturation_with_units(
            units, sflint::FmpzConstRef(ell),
            sflint::FmpzConstRef(aux_bound)));
    assert(context.relation_saturation_status() ==
           silex::ProofState::verified);
    assert(context.relation_saturation_record_count() == 1);

    sflint::Fmpz record_ell;
    silex::ProofState status = silex::ProofState::not_checked;
    assert(context.relation_saturation_record(
            sflint::FmpzRef(record_ell), status, 0));
    assert(sflint::fmpz_equal_si(record_ell, 2));
    assert(status == silex::ProofState::verified);
    auto saturation_record = context.relation_saturation_record(0);
    assert(saturation_record.has_value());
    assert(sflint::fmpz_equal_si(saturation_record->ell, 2));
    assert(saturation_record->status == silex::ProofState::verified);
    assert(context.certification_status() ==
           silex::CertificationMode::unknown);

    assert(set_fmpz_si(ell, 4));
    assert(!context.try_prove_relation_saturation_with_units(
            units, sflint::FmpzConstRef(ell),
            sflint::FmpzConstRef(aux_bound)));
    assert(context.relation_saturation_status() ==
           silex::ProofState::verified);

    return 0;
}

int test_relation_saturation_bounded_append_with_units_degree_one() {
    silex::NumberField field = degree_one_field();
    silex::Order order;
    order = silex::test::equation_order(field);

    silex::ClassGroupContext context(order);
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 2));
    assert(context.build_factor_base(sflint::FmpzConstRef(bound)));

    const silex::FactorBase* base = context.factor_base();
    assert(base != nullptr);
    silex::Relation relation(*base);
    silex::Element alpha(field);
    assert(alpha.set_si(-4));
    assert(relation.set_generator(alpha));
    assert(context.append_relation(relation));
    assert(context.publish_presentation());
    assert(context.has_presentation());
    assert(context.relation_count() == 1);

    sflint::Fmpz order_out;
    assert(context.order(sflint::FmpzRef(order_out)));
    assert(sflint::fmpz_equal_si(order_out, 2));

    silex::OrderUnitGroup units;
    assert(units.compute(order));
    assert(units.certification_status() == silex::CertificationMode::proven);

    sflint::Fmpz aux_bound;
    assert(set_fmpz_si(aux_bound, 3));
    bool changed = false;
    bool saturated = false;
    assert(context.saturate_relations_bounded_with_units(
            changed, saturated, units, sflint::FmpzConstRef(aux_bound), 1,
            1));
    assert(changed);
    assert(saturated);
    assert(context.has_presentation());
    assert(context.relation_count() == 2);
    assert(context.relation_source_count(
                   silex::ClassGroupRelationSource::Saturation) == 1);

    silex::ClassGroupRelationSource source =
            silex::ClassGroupRelationSource::Unknown;
    assert(context.relation_source(source, 1));
    assert(source == silex::ClassGroupRelationSource::Saturation);
    assert(context.order(sflint::FmpzRef(order_out)));
    assert(sflint::fmpz_equal_si(order_out, 1));
    assert(context.relation_saturation_status() ==
           silex::ProofState::verified);
    assert(context.relation_saturation_record_count() == 1);

    sflint::Fmpz record_ell;
    silex::ProofState status = silex::ProofState::not_checked;
    assert(context.relation_saturation_record(
            sflint::FmpzRef(record_ell), status, 0));
    assert(sflint::fmpz_equal_si(record_ell, 2));
    assert(status == silex::ProofState::verified);
    auto saturation_record = context.relation_saturation_record(0);
    assert(saturation_record.has_value());
    assert(sflint::fmpz_equal_si(saturation_record->ell, 2));
    assert(saturation_record->status == silex::ProofState::verified);
    assert(context.unit_proof_status() == silex::ProofState::verified);
    assert(context.regulator_proof_status() == silex::ProofState::verified);

    return 0;
}

// Saturation installs the evaluated ell-th root beta with the divided row
// (the kernel combination of the stored rows, divided by ell) instead of
// re-factoring beta.  Re-factoring each saturation-appended generator with
// Relation::set_generator is the oracle: its row must equal the stored row.
//
// A grh class/unit computation supplies the factor base, relations and
// units.  Its relations are then replaced by their ell-th powers (generator
// g^ell with row ell * row), so the relation index gains ell-power factors
// and saturation with units at ell must append ell-th roots.  The fields
// are x^2 - x - 25000000000002 (d = 10^14 + 9, ell = 2 and 3) and the
// degree-4 field x^4 - 7 (ell = 2 and 3).
int test_saturation_relations_match_refactored_generator() {
    struct Row {
        std::vector<slong> coefficients;
        std::vector<slong> ells;
    };
    const std::vector<Row> rows = {
            {{-25000000000002, -1, 1}, {2, 3}},
            {{-7, 0, 0, 0, 1}, {2, 3}},
    };

    for (const Row& row : rows) {
        sflint::FmpqPoly polynomial;
        sflint::fmpq_poly_zero(polynomial);
        for (std::size_t i = 0; i < row.coefficients.size(); ++i) {
            sflint::fmpq_poly_set_coeff_si(polynomial, static_cast<slong>(i),
                                           row.coefficients[i]);
        }
        silex::NumberField field = silex::test::field_by_polynomial(
                sflint::FmpqPolyConstRef(polynomial));
        silex::Order equation = silex::test::equation_order(field);
        silex::Order maximal(field);
        assert(maximal.maximal_order(equation));

        silex::ClassGroupComputeOptions options;
        sflint::Fmpz bound;
        assert(silex::factor_base_class_group_bound(sflint::FmpzRef(bound),
                                                   maximal));
        if (sflint::fmpz_cmp_ui(sflint::FmpzConstRef(bound), 2) < 0) {
            sflint::fmpz_set_ui(sflint::FmpzRef(bound), 2);
        }
        if (maximal.degree() >= 3) {
            options.max_candidates = 5000;
            options.max_relations = 500;
        }
        options.requested_certification = silex::CertificationMode::grh;

        silex::ClassGroupContext computed;
        silex::OrderUnitGroup units;
        silex::detail::ClassUnitTransactionReport audit;
        assert(silex::detail::compute_class_unit_transaction(
                units, computed, maximal, sflint::FmpzConstRef(bound),
                options, 128, audit));
        const silex::FactorBase* base = computed.factor_base();
        assert(base != nullptr);
        const slong relation_count = computed.relation_count();
        const slong generator_count = computed.generator_count();
        sflint::FmpzMat computed_rows(relation_count, generator_count);
        assert(computed.relations(sflint::FmpzMatRef(computed_rows)));

        for (int with_units = 0; with_units < 2; ++with_units)
        for (slong ell : row.ells) {
            sflint::Fmpz ell_fmpz;
            assert(set_fmpz_si(ell_fmpz, ell));

            silex::ClassGroupContext context(maximal);
            assert(context.set_factor_base(*base));
            for (slong j = 0; j < relation_count; ++j) {
                silex::Element generator(field);
                silex::Element power(field);
                assert(computed.relation_generator(generator, j));
                assert(power.pow_fmpz(generator,
                                      sflint::FmpzConstRef(ell_fmpz)));
                sflint::FmpzMat power_row(1, generator_count);
                for (slong i = 0; i < generator_count; ++i) {
                    sflint::fmpz_mul(
                            sflint::fmpz_mat_entry(power_row, 0, i),
                            sflint::fmpz_mat_entry(
                                    sflint::FmpzMatConstRef(computed_rows), j,
                                    i),
                            sflint::FmpzConstRef(ell_fmpz));
                }
                silex::Relation relation(*base);
                assert(silex::detail::RelationAccess::
                               set_relation_from_known_row(
                                       relation, *base, power,
                                       sflint::FmpzMatConstRef(power_row)));
                assert(context.append_relation(relation));
            }
            assert(context.publish_presentation());

            sflint::Fmpz aux_bound;
            assert(set_fmpz_si(aux_bound, 200));
            bool changed = false;
            bool saturated = false;
            if (with_units != 0) {
                assert(context.saturate_relations_bounded_with_units(
                        changed, saturated, units,
                        sflint::FmpzConstRef(aux_bound), 2, 2));
            } else {
                // The class-only pass (saturation_relation).
                assert(silex::detail::ClassGroupRelationSearchAccess::
                               saturate_relations_bounded(
                                       context, changed, saturated,
                                       sflint::FmpzConstRef(aux_bound), 2,
                                       2));
            }
            assert(changed);
            const slong appended = context.relation_source_count(
                    silex::ClassGroupRelationSource::Saturation);
            assert(appended > 0);

            const slong count = context.relation_count();
            sflint::FmpzMat stored(count, generator_count);
            assert(context.relations(sflint::FmpzMatRef(stored)));
            slong checked = 0;
            for (slong j = 0; j < count; ++j) {
                silex::ClassGroupRelationSource source =
                        silex::ClassGroupRelationSource::Unknown;
                assert(context.relation_source(source, j));
                if (source != silex::ClassGroupRelationSource::Saturation) {
                    continue;
                }
                silex::Element generator(field);
                assert(context.relation_generator(generator, j));
                silex::Relation oracle(*base);
                assert(oracle.set_generator(generator));
                sflint::FmpzMat exponents(1, generator_count);
                assert(oracle.exponents(sflint::FmpzMatRef(exponents)));
                for (slong i = 0; i < generator_count; ++i) {
                    assert(sflint::fmpz_equal(
                            sflint::fmpz_mat_entry(
                                    sflint::FmpzMatConstRef(exponents), 0,
                                    i),
                            sflint::fmpz_mat_entry(
                                    sflint::FmpzMatConstRef(stored), j, i)));
                }
                ++checked;
            }
            assert(checked == appended);
        }
    }
    return 0;
}

// Stacks residue characters until the reference stopping rule holds.
void grow_candidate_filter_to_stop(
        silex::detail::RelationSaturationCandidateFilter& filter) {
    while (filter.available && !filter.stopped) {
        const slong before = filter.stacked_prime_count;
        assert(silex::detail::relation_saturation_candidate_filter_grow(filter));
        // One degree-one prime per call: the cost gate stacks no more.
        assert(filter.stacked_prime_count == before + 1);
    }
}

slong candidate_filter_kernel_dimension(
        const silex::detail::RelationSaturationCandidateFilter& filter) {
    return filter.width - static_cast<slong>(filter.rows.size());
}

// The stacked residue-character filter of the class-relation saturation
// with units.  Over Q with the single relation -4 and the torsion generator
// -1 at ell = 2, only (-4) * (-1) = 4 is a square, so the common kernel of the
// quadratic characters is spanned by (1, 1); a row outside it is ruled out.
// The stack stops once the dimension has stayed the same for more than
// stable * width = 1.5 * 2 primes; a failed power test doubles stable and
// lets it grow to more than 3 * 2.
int test_relation_saturation_candidate_filter_degree_one() {
    silex::NumberField field = degree_one_field();
    silex::Order order = silex::test::equation_order(field);
    assert(order.is_maximal());

    silex::ClassGroupContext context(order);
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 2));
    assert(context.build_factor_base(sflint::FmpzConstRef(bound)));
    const silex::FactorBase* base = context.factor_base();
    assert(base != nullptr);
    silex::Relation relation(*base);
    silex::Element alpha(field);
    assert(alpha.set_si(-4));
    assert(relation.set_generator(alpha));
    assert(context.append_relation(relation));
    assert(context.publish_presentation());

    silex::OrderUnitGroup units;
    assert(units.compute(order));
    assert(units.free_rank() == 0);

    sflint::Fmpz ell;
    assert(set_fmpz_si(ell, 2));
    silex::detail::RelationSaturationCandidateFilter filter;
    assert(silex::detail::relation_saturation_candidate_filter_start(
            filter, context, units, true, sflint::FmpzConstRef(ell)));
    assert(filter.available);
    assert(filter.width == 2);
    assert(filter.stable == 1.5);
    assert(filter.rows.empty() && !filter.stopped);

    // Rows (3, 1) = (1, 1) mod 2 and (1, 0), (0, 1) as exponent vectors.
    sflint::FmpzMat rows(3, 2);
    sflint::fmpz_set_si(sflint::fmpz_mat_entry(rows, 0, 0), 3);
    sflint::fmpz_set_si(sflint::fmpz_mat_entry(rows, 0, 1), 1);
    sflint::fmpz_set_si(sflint::fmpz_mat_entry(rows, 1, 0), 1);
    sflint::fmpz_set_si(sflint::fmpz_mat_entry(rows, 2, 1), 1);
    // An empty stack rules nothing out.
    for (slong i = 0; i < 3; ++i) {
        bool ruled_out = true;
        assert(silex::detail::relation_saturation_candidate_filter_rules_out(
                ruled_out, filter, sflint::FmpzMatConstRef(rows), i));
        assert(!ruled_out);
    }

    grow_candidate_filter_to_stop(filter);
    assert(filter.stopped);
    assert(candidate_filter_kernel_dimension(filter) == 1);
    assert(!silex::detail::relation_saturation_candidate_filter_kernel_empty(
            filter));
    assert(filter.stable_count == 4);
    const bool expected_ruled_out[] = {false, true, true};
    for (slong i = 0; i < 3; ++i) {
        bool ruled_out = !expected_ruled_out[i];
        assert(silex::detail::relation_saturation_candidate_filter_rules_out(
                ruled_out, filter, sflint::FmpzMatConstRef(rows), i));
        assert(ruled_out == expected_ruled_out[i]);
    }

    silex::detail::relation_saturation_candidate_filter_failed_power_test(
            filter);
    assert(filter.stable == 3.0);
    assert(!filter.stopped);
    grow_candidate_filter_to_stop(filter);
    assert(filter.stable_count == 7);
    assert(candidate_filter_kernel_dimension(filter) == 1);
    return 0;
}

// The count gate of the filter: over Q with the relation -4 and the torsion
// generator -1 at ell = 2 there are two inputs, so the first two candidates
// are power tested without starting the filter.  The third starts it and
// stacks one prime; screening on until the stack stops rules out (1, 0),
// since -4 is not a square.
int test_relation_saturation_candidate_filter_count_gate() {
    silex::NumberField field = degree_one_field();
    silex::Order order = silex::test::equation_order(field);
    silex::ClassGroupContext context(order);
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 2));
    assert(context.build_factor_base(sflint::FmpzConstRef(bound)));
    const silex::FactorBase* base = context.factor_base();
    assert(base != nullptr);
    silex::Relation relation(*base);
    silex::Element alpha(field);
    assert(alpha.set_si(-4));
    assert(relation.set_generator(alpha));
    assert(context.append_relation(relation));
    assert(context.publish_presentation());
    silex::OrderUnitGroup units;
    assert(units.compute(order));

    sflint::Fmpz ell;
    assert(set_fmpz_si(ell, 2));
    sflint::FmpzMat rows(1, 2);
    sflint::fmpz_set_si(sflint::fmpz_mat_entry(rows, 0, 0), 1);
    silex::detail::RelationSaturationCandidateFilter filter;
    bool ruled_out = true;
    for (slong tests = 1; tests <= 2; ++tests) {
        silex::detail::relation_saturation_candidate_filter_screen(
                ruled_out, filter, context, units, true,
                sflint::FmpzConstRef(ell), sflint::FmpzMatConstRef(rows), 0);
        assert(!ruled_out);
        assert(!filter.started);
        assert(filter.stacked_prime_count == 0);
        assert(filter.power_tests == tests);
    }
    silex::detail::relation_saturation_candidate_filter_screen(
            ruled_out, filter, context, units, true,
            sflint::FmpzConstRef(ell), sflint::FmpzMatConstRef(rows), 0);
    assert(filter.started && filter.available);
    assert(filter.width == 2);
    assert(filter.stacked_prime_count == 1);
    while (!ruled_out && !filter.stopped) {
        silex::detail::relation_saturation_candidate_filter_screen(
                ruled_out, filter, context, units, true,
                sflint::FmpzConstRef(ell), sflint::FmpzMatConstRef(rows), 0);
    }
    assert(ruled_out);
    return 0;
}

// The round memo of the saturation with units: a kernel row run without an
// appended relation is settled for the rest of the round, matched by its
// exact entries in any later per-prime kernel, and the filter's lazy start
// keeps it.  A row with a negative entry is never settled.
int test_relation_saturation_round_settled_rows() {
    silex::detail::RelationSaturationCandidateFilter filter;
    sflint::FmpzMat first(2, 3);
    sflint::fmpz_set_si(sflint::fmpz_mat_entry(first, 0, 0), 1);
    sflint::fmpz_set_si(sflint::fmpz_mat_entry(first, 0, 2), 1);
    sflint::fmpz_set_si(sflint::fmpz_mat_entry(first, 1, 1), 1);
    assert(!silex::detail::relation_saturation_round_row_settled(
            filter, sflint::FmpzMatConstRef(first), 0));
    silex::detail::relation_saturation_round_settle_row(
            filter, sflint::FmpzMatConstRef(first), 0);
    silex::detail::relation_saturation_round_settle_row(
            filter, sflint::FmpzMatConstRef(first), 0);
    assert(filter.settled_rows.size() == 1);
    assert(silex::detail::relation_saturation_round_row_settled(
            filter, sflint::FmpzMatConstRef(first), 0));
    assert(!silex::detail::relation_saturation_round_row_settled(
            filter, sflint::FmpzMatConstRef(first), 1));

    // The same exponent vector as another prime's kernel row.
    sflint::FmpzMat second(2, 3);
    sflint::fmpz_set_si(sflint::fmpz_mat_entry(second, 0, 1), 1);
    sflint::fmpz_set_si(sflint::fmpz_mat_entry(second, 1, 0), 1);
    sflint::fmpz_set_si(sflint::fmpz_mat_entry(second, 1, 2), 1);
    assert(!silex::detail::relation_saturation_round_row_settled(
            filter, sflint::FmpzMatConstRef(second), 0));
    assert(silex::detail::relation_saturation_round_row_settled(
            filter, sflint::FmpzMatConstRef(second), 1));
    // Only the exact entries match: (3, 0, 1) is not (1, 0, 1).
    sflint::fmpz_set_si(sflint::fmpz_mat_entry(second, 1, 0), 3);
    assert(!silex::detail::relation_saturation_round_row_settled(
            filter, sflint::FmpzMatConstRef(second), 1));
    sflint::fmpz_set_si(sflint::fmpz_mat_entry(second, 1, 0), -1);
    silex::detail::relation_saturation_round_settle_row(
            filter, sflint::FmpzMatConstRef(second), 1);
    assert(filter.settled_rows.size() == 1);
    assert(!silex::detail::relation_saturation_round_row_settled(
            filter, sflint::FmpzMatConstRef(second), 1));

    silex::NumberField field = degree_one_field();
    silex::Order order = silex::test::equation_order(field);
    silex::ClassGroupContext context(order);
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 2));
    assert(context.build_factor_base(sflint::FmpzConstRef(bound)));
    const silex::FactorBase* base = context.factor_base();
    assert(base != nullptr);
    silex::Relation relation(*base);
    silex::Element alpha(field);
    assert(alpha.set_si(-4));
    assert(relation.set_generator(alpha));
    assert(context.append_relation(relation));
    assert(context.publish_presentation());
    silex::OrderUnitGroup units;
    assert(units.compute(order));
    sflint::Fmpz ell;
    assert(set_fmpz_si(ell, 2));
    assert(silex::detail::relation_saturation_candidate_filter_start(
            filter, context, units, true, sflint::FmpzConstRef(ell)));
    assert(silex::detail::relation_saturation_round_row_settled(
            filter, sflint::FmpzMatConstRef(first), 0));
    return 0;
}

// Q(sqrt(-23)) (x^2 = x - 6) has h = 3.  The factor base up to 3 with the
// relations generated by 4, 3, x and 1 + x gives h_cand = 6, so the exact
// index h_cand / h is 2.
void prepare_minus_23_index_two_candidate(silex::ClassGroupContext& context,
                                          const silex::Order& order) noexcept {
    const silex::NumberField* field = order.parent();
    assert(field != nullptr);
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 3));
    context = silex::ClassGroupContext(order);
    assert(context.build_factor_base(sflint::FmpzConstRef(bound)));
    const silex::FactorBase* base = context.factor_base();
    assert(base != nullptr);
    // Generators a + b x with x^2 = x - 6: 4, 3, x, 1 + x.
    const slong generators[][2] = {{4, 0}, {3, 0}, {0, 1}, {1, 1}};
    for (const auto& generator : generators) {
        sflint::FmpqPoly polynomial;
        sflint::fmpq_poly_zero(polynomial);
        sflint::fmpq_poly_set_coeff_si(polynomial, 0, generator[0]);
        sflint::fmpq_poly_set_coeff_si(polynomial, 1, generator[1]);
        silex::Element alpha(*field);
        assert(alpha.set_fmpq_poly(sflint::FmpqPolyConstRef(polynomial)));
        silex::Relation relation(*base);
        assert(relation.set_generator(alpha));
        assert(context.append_relation(relation));
    }
    assert(context.publish_presentation());
    sflint::Fmpz order_out;
    assert(context.order(sflint::FmpzRef(order_out)));
    assert(sflint::fmpz_equal_si(order_out, 6));
}

#if defined(SILEX_ENABLE_PROFILING) && SILEX_ENABLE_PROFILING
struct SettledRowCounter {
    long candidates = 0;
    long settled = 0;
};

void settled_row_callback(void* user,
                          silex::DiagnosticsModule,
                          silex::ProfileEvent event,
                          const char*,
                          const char* label) noexcept {
    if (event != silex::ProfileEvent::event || label == nullptr) {
        return;
    }
    auto* counter = static_cast<SettledRowCounter*>(user);
    if (std::strcmp(label,
                    "class_group.saturation_relation_candidate_with_units") ==
        0) {
        ++counter->candidates;
    } else if (std::strcmp(label,
                           "class_group.saturation_row_settled_with_units") ==
               0) {
        ++counter->settled;
    }
}

// The scan of the saturation with units skips a kernel row the round has
// already run.  In Z[sqrt 2] with the single relation -2 = -(sqrt 2)^2 the
// scan at ell = 2 meets the non-squares of the stacked kernel (the unit
// 1 + sqrt 2, -1, -2 alone) at several auxiliary primes before the square
// -2 * (-1) appends, so the skip event fires.
int test_relation_saturation_scan_skips_settled_rows() {
    silex::NumberField field = silex::test::quadratic_field(2);
    silex::Order order = silex::test::equation_order(field);
    silex::OrderUnitGroup units;
    assert(units.compute(order));
    silex::DiagnosticsContext diagnostics;
    silex::diagnostics_context_init(diagnostics);
    SettledRowCounter counter;
    silex::diagnostics_set_profiling(
            diagnostics, true,
            silex::diagnostics_module_bit(silex::DiagnosticsModule::class_group),
            settled_row_callback, &counter);

    silex::ClassGroupContext context(order);
    sflint::Fmpz factor_base_bound;
    assert(set_fmpz_si(factor_base_bound, 2));
    assert(context.build_factor_base(sflint::FmpzConstRef(factor_base_bound)));
    silex::Relation relation(*context.factor_base());
    silex::Element alpha(field);
    assert(alpha.set_si(-2));
    assert(relation.set_generator(alpha));
    assert(context.append_relation(relation));
    assert(context.publish_presentation());
    context.set_diagnostics(&diagnostics);

    sflint::Fmpz aux_bound;
    assert(set_fmpz_si(aux_bound, 9));
    bool changed = false;
    bool saturated = false;
    assert(context.saturate_relations_bounded_with_units(
            changed, saturated, units, sflint::FmpzConstRef(aux_bound), 1,
            1));
    assert(changed);
    assert(counter.candidates > 0);
    assert(counter.settled > 0);
    return 0;
}

struct PivotRandomIdealCounter {
    long passes = 0;
    long draws = 0;
    long draws_this_pass = 0;
    long passes_with_two_draws = 0;
    long pivot_searches = 0;
    // Published class group of the computation: invariants, and order (-1
    // when no presentation is published).
    std::vector<long> invariants;
    long class_order = -1;
};

void pivot_random_ideal_callback(void* user,
                                 silex::DiagnosticsModule,
                                 silex::ProfileEvent event,
                                 const char*,
                                 const char* label) noexcept {
    if (event != silex::ProfileEvent::begin_scope || label == nullptr) {
        return;
    }
    auto* counter = static_cast<PivotRandomIdealCounter*>(user);
    if (std::strcmp(label, "class_group.route.pivot_order") == 0) {
        ++counter->passes;
        counter->draws_this_pass = 0;
    } else if (std::strcmp(label,
                           "class_group.pivot_lll_ideal.random_next") == 0) {
        ++counter->draws;
        if (++counter->draws_this_pass == 2) {
            ++counter->passes_with_two_draws;
        }
    } else if (std::strcmp(label, "class_group.pivot_lll_ideal.multiply") ==
               0) {
        ++counter->pivot_searches;
    }
}

PivotRandomIdealCounter grh_pivot_random_ideal_counts(
        const silex::NumberField& field) {
    silex::Order equation = silex::test::equation_order(field);
    silex::Order maximal(field);
    assert(maximal.maximal_order(equation));

    sflint::Fmpz bound;
    assert(silex::factor_base_class_group_bound(sflint::FmpzRef(bound),
                                               maximal));
    silex::ClassGroupComputeOptions options;
    options.max_candidates = 5000;
    options.max_relations = 1000;
    options.requested_certification = silex::CertificationMode::grh;

    silex::DiagnosticsContext diagnostics;
    silex::diagnostics_context_init(diagnostics);
    PivotRandomIdealCounter counter;
    silex::diagnostics_set_profiling(
            diagnostics, true,
            silex::diagnostics_module_bit(silex::DiagnosticsModule::class_group),
            pivot_random_ideal_callback, &counter);
    options.diagnostics = &diagnostics;

    silex::ClassGroupContext computed;
    silex::OrderUnitGroup units;
    silex::detail::ClassUnitTransactionReport audit;
    assert(silex::detail::compute_class_unit_transaction(
            units, computed, maximal, sflint::FmpzConstRef(bound), options,
            128, audit));
    if (computed.has_presentation()) {
        for (slong i = 0; i < computed.invariant_count(); ++i) {
            const std::optional<sflint::Fmpz> invariant = computed.invariant(i);
            assert(invariant.has_value() && sflint::fmpz_fits_si(*invariant));
            counter.invariants.push_back(sflint::fmpz_get_si(*invariant));
        }
        const std::optional<sflint::Fmpz> order = computed.order();
        assert(order.has_value() && sflint::fmpz_fits_si(*order));
        counter.class_order = sflint::fmpz_get_si(*order);
    }
    return counter;
}

// Below degree 30 the pivot relation search draws a new random-walk ideal
// for every pivot it searches (reference
// `class_group_new_relations_via_lll`).  x^3 - 2x - 5 (discriminant -643)
// has class group Z/2 (LMFDB number field 3.1.643.1).
int test_pivot_search_draws_ideal_per_pivot_cubic() {
    const PivotRandomIdealCounter counter =
            grh_pivot_random_ideal_counts(cubic_field(-2, -5));
    assert(counter.pivot_searches > 0);
    assert(counter.draws == counter.pivot_searches);
    assert(counter.class_order == 2);
    assert(counter.invariants == std::vector<long>{2});
    return 0;
}

#endif

struct PreparedTransactionResult {
    std::vector<long> invariants;
    sflint::Arb regulator;
    silex::CertificationMode class_certification =
            silex::CertificationMode::unknown;
    silex::CertificationMode unit_certification =
            silex::CertificationMode::unknown;
    slong relation_count = 0;
    slong rows_precision = 0;
    sflint::ArbMat rows{0, 0};
};

// One grh class/unit transaction on a fresh maximal order of `field`, after
// building that order's Minkowski rows at
// small_lll_initial_embedding_precision when `prepare` holds.  Records the
// rows the order holds before and after the transaction.
PreparedTransactionResult prepared_transaction(const silex::NumberField& field,
                                               bool prepare,
                                               sflint::ArbMat& rows_before,
                                               slong& precision_before) {
    silex::Order equation = silex::test::equation_order(field);
    silex::Order maximal(field);
    assert(maximal.maximal_order(equation));
    const slong degree = maximal.degree();
    precision_before = 0;
    if (prepare) {
        const slong precision = silex::detail::relation_search::
                small_lll_initial_embedding_precision(degree);
        assert(precision > 0);
        sflint::ArbMat prepared(degree, degree);
        assert(silex::detail::order_minkowski_embedding_rows(
                sflint::ArbMatRef(prepared), maximal, precision));
        const sflint::ArbMat* held =
                silex::detail::OrderAccess::cached_minkowski_embedding_rows(
                        precision_before, maximal);
        assert(held != nullptr && precision_before == precision);
        rows_before = sflint::ArbMat(degree, degree);
        sflint::arb_mat_set(sflint::ArbMatRef(rows_before),
                            sflint::ArbMatConstRef(*held));
    }

    sflint::Fmpz bound;
    assert(silex::factor_base_class_group_bound(sflint::FmpzRef(bound),
                                               maximal));
    silex::ClassGroupComputeOptions options;
    options.max_candidates = 5000;
    options.max_relations = 1000;
    options.requested_certification = silex::CertificationMode::grh;
    silex::ClassGroupContext computed;
    silex::OrderUnitGroup units;
    silex::detail::ClassUnitTransactionReport audit;
    assert(silex::detail::compute_class_unit_transaction(
            units, computed, maximal, sflint::FmpzConstRef(bound), options,
            128, audit));

    PreparedTransactionResult result;
    assert(computed.has_presentation());
    for (slong i = 0; i < computed.invariant_count(); ++i) {
        const std::optional<sflint::Fmpz> invariant = computed.invariant(i);
        assert(invariant.has_value() && sflint::fmpz_fits_si(*invariant));
        result.invariants.push_back(sflint::fmpz_get_si(*invariant));
    }
    assert(units.regulator(sflint::ArbRef(result.regulator)));
    result.class_certification = audit.class_group_certification;
    result.unit_certification = audit.unit_group_certification;
    result.relation_count = computed.relation_count();
    const sflint::ArbMat* held =
            silex::detail::OrderAccess::cached_minkowski_embedding_rows(
                    result.rows_precision, maximal);
    assert(held != nullptr);
    result.rows = sflint::ArbMat(degree, degree);
    sflint::arb_mat_set(sflint::ArbMatRef(result.rows),
                        sflint::ArbMatConstRef(*held));
    return result;
}

// The warm-repeat preparation of tools/class_unit_instance.cpp: Minkowski
// rows built on the maximal order at small_lll_initial_embedding_precision
// before the transaction are the rows the transaction's first request
// reads.  The transaction keeps them (no rebuild at another precision) and
// publishes the same class group, regulator ball and certifications as on
// an unprepared order, whose first request builds rows at that same
// precision.  x^3 - 2x - 5 has class group Z/2 (LMFDB 3.1.643.1).
int test_prepared_order_rows_reused_by_transaction() {
    const silex::NumberField field = cubic_field(-2, -5);
    assert(silex::detail::relation_search::
                   small_lll_initial_embedding_precision(3) == 200 + 64);
    assert(silex::detail::relation_search::
                   small_lll_initial_embedding_precision(100) == 400 + 64);
    assert(silex::detail::relation_search::
                   small_lll_initial_embedding_precision(0) == 0);

    sflint::ArbMat unused(0, 0);
    slong unused_precision = 0;
    const PreparedTransactionResult cold =
            prepared_transaction(field, false, unused, unused_precision);
    sflint::ArbMat rows_before(0, 0);
    slong precision_before = 0;
    const PreparedTransactionResult warm =
            prepared_transaction(field, true, rows_before, precision_before);

    assert(cold.rows_precision ==
           silex::detail::relation_search::
                   small_lll_initial_embedding_precision(3));
    assert(warm.rows_precision == precision_before);
    assert(::arb_mat_equal(warm.rows.raw(), rows_before.raw()) != 0);
    assert(::arb_mat_equal(warm.rows.raw(), cold.rows.raw()) != 0);

    assert(cold.invariants == std::vector<long>{2});
    assert(warm.invariants == cold.invariants);
    assert(::arb_equal(warm.regulator.raw(), cold.regulator.raw()) != 0);
    assert(warm.class_certification == cold.class_certification);
    assert(warm.unit_certification == cold.unit_certification);
    assert(warm.relation_count == cold.relation_count);
    return 0;
}

#if defined(SILEX_ENABLE_PROFILING) && SILEX_ENABLE_PROFILING
// From degree 30 on, one random-walk ideal R serves a whole pass over the
// pivots and is multiplied by each pivot's prime power, as the reference
// buch2.c:rnd_rel draws R once for every prime of L_jid.  Q(zeta_64),
// degree 32, has class group Z/17 (Washington, Introduction to Cyclotomic
// Fields, class number tables).  It is defined here by
// Phi_64(x + 1) = (x + 1)^32 + 1, which is not exactly Phi_64, so the grh
// search adds no cyclotomic Galois images (relation_candidate.cpp); those
// would end the pivot search before a pass searches several pivots.
int test_pivot_search_draws_one_ideal_per_pass_degree_32() {
    sflint::FmpqPoly polynomial;
    sflint::fmpq_poly_zero(polynomial);
    slong binomial = 1;
    for (slong k = 0; k <= 32; ++k) {
        sflint::fmpq_poly_set_coeff_si(polynomial, k,
                                       k == 0 ? binomial + 1 : binomial);
        binomial = binomial * (32 - k) / (k + 1);
    }
    const PivotRandomIdealCounter counter = grh_pivot_random_ideal_counts(
            silex::test::field_by_polynomial(
                    sflint::FmpqPolyConstRef(polynomial)));
    assert(counter.draws > 0);
    assert(counter.passes_with_two_draws == 0);
    assert(counter.draws <= counter.passes);
    assert(counter.pivot_searches > counter.draws);
    assert(counter.class_order == 17);
    assert(counter.invariants == std::vector<long>{17});
    return 0;
}

void smooth_norm_found_callback(void* user,
                                silex::DiagnosticsModule,
                                silex::ProfileEvent event,
                                const char*,
                                const char* label) noexcept {
    if (event == silex::ProfileEvent::event && label != nullptr &&
        std::strcmp(label,
                    "class_group.partial_relation_smooth_norm_found") == 0) {
        ++*static_cast<long*>(user);
    }
}

// The grh relation search keeps partial relations whose norm is smooth
// over the base's rational primes through the smooth-norm route of
// try_partial_relation_ (one decomposition of the deficient rational
// prime), not the full ideal factorization.
long grh_smooth_norm_partial_count(const silex::NumberField& field) {
    silex::Order equation = silex::test::equation_order(field);
    silex::Order maximal(field);
    assert(maximal.maximal_order(equation));

    sflint::Fmpz bound;
    assert(silex::factor_base_class_group_bound(sflint::FmpzRef(bound),
                                               maximal));
    silex::ClassGroupComputeOptions options;
    options.max_candidates = 5000;
    options.max_relations = 1000;
    options.requested_certification = silex::CertificationMode::grh;

    silex::DiagnosticsContext diagnostics;
    silex::diagnostics_context_init(diagnostics);
    long found = 0;
    silex::diagnostics_set_profiling(
            diagnostics, true,
            silex::diagnostics_module_bit(silex::DiagnosticsModule::class_group),
            smooth_norm_found_callback, &found);
    options.diagnostics = &diagnostics;

    silex::ClassGroupContext computed;
    silex::OrderUnitGroup units;
    silex::detail::ClassUnitTransactionReport audit;
    assert(silex::detail::compute_class_unit_transaction(
            units, computed, maximal, sflint::FmpzConstRef(bound), options,
            128, audit));
    return found;
}

int test_grh_partial_relations_take_smooth_norm_route() {
    // x^3 + 3x + 17: the grh run keeps smooth-norm partials.
    assert(grh_smooth_norm_partial_count(cubic_field(3, 17)) > 0);
    return 0;
}
#endif

// The pivot relation search reuses one random ideal per pass exactly from
// degree 30 on.
int test_pivot_search_pass_random_ideal_degree_gate() {
    using silex::detail::relation_search::pivot_search_reuses_pass_random_ideal;
    assert(!pivot_search_reuses_pass_random_ideal(1));
    assert(!pivot_search_reuses_pass_random_ideal(2));
    assert(!pivot_search_reuses_pass_random_ideal(29));
    assert(pivot_search_reuses_pass_random_ideal(30));
    assert(pivot_search_reuses_pass_random_ideal(40));
    return 0;
}

// On the Q(sqrt(-23)) candidate above (h_cand = 6, h = 3) the relations are
// already 3-saturated, so at ell = 3 (no torsion column: w = 2) no nonzero
// exponent vector mod 3 makes the relation generators a cube and the stacked
// kernel is empty.  At ell = 2 the generator 4 is a square, so (1, 0, 0, 0, 0)
// lies in the kernel and 3 (not a square in K) does not.
int test_relation_saturation_candidate_filter_minus_23() {
    silex::NumberField field = shifted_quadratic_field(-1, 6);
    silex::Order equation = silex::test::equation_order(field);
    silex::Order order(field);
    assert(order.maximal_order(equation));
    assert(order.is_maximal());

    silex::OrderUnitGroup units;
    assert(units.compute(order));
    assert(units.free_rank() == 0);
    silex::ClassGroupContext context;
    prepare_minus_23_index_two_candidate(context, order);

    sflint::Fmpz ell;
    assert(set_fmpz_si(ell, 3));
    silex::detail::RelationSaturationCandidateFilter filter;
    assert(silex::detail::relation_saturation_candidate_filter_start(
            filter, context, units, false, sflint::FmpzConstRef(ell)));
    assert(filter.available);
    assert(filter.width == 4);
    grow_candidate_filter_to_stop(filter);
    assert(silex::detail::relation_saturation_candidate_filter_kernel_empty(
            filter));
    // An empty kernel ends the stack; a failed test does not reopen it.
    silex::detail::relation_saturation_candidate_filter_failed_power_test(
            filter);
    assert(filter.stopped && filter.stable == 1.5);

    assert(set_fmpz_si(ell, 2));
    silex::detail::RelationSaturationCandidateFilter square_filter;
    assert(silex::detail::relation_saturation_candidate_filter_start(
            square_filter, context, units, true, sflint::FmpzConstRef(ell)));
    assert(square_filter.available);
    assert(square_filter.width == 5);
    grow_candidate_filter_to_stop(square_filter);
    const slong dimension = candidate_filter_kernel_dimension(square_filter);
    assert(dimension >= 1 && dimension < 5);
    sflint::FmpzMat rows(2, 5);
    sflint::fmpz_set_si(sflint::fmpz_mat_entry(rows, 0, 0), 1);
    sflint::fmpz_set_si(sflint::fmpz_mat_entry(rows, 1, 1), 1);
    bool ruled_out = true;
    assert(silex::detail::relation_saturation_candidate_filter_rules_out(
            ruled_out, square_filter, sflint::FmpzMatConstRef(rows), 0));
    assert(!ruled_out);
    assert(silex::detail::relation_saturation_candidate_filter_rules_out(
            ruled_out, square_filter, sflint::FmpzMatConstRef(rows), 1));
    assert(ruled_out);
    return 0;
}

// The filter is not used when the defining polynomial is not monic integral:
// the auxiliary primes are then not known to avoid the index.  Q given by
// 2x + 1 has a maximal order and a unit group, but the filter reports itself
// unavailable.
int test_relation_saturation_candidate_filter_needs_nice_polynomial() {
    sflint::FmpqPoly polynomial;
    sflint::fmpq_poly_zero(polynomial);
    sflint::fmpq_poly_set_coeff_si(polynomial, 1, 2);
    sflint::fmpq_poly_set_coeff_si(polynomial, 0, 1);
    silex::NumberField field = silex::test::field_by_polynomial(
            sflint::FmpqPolyConstRef(polynomial));
    sflint::FmpqMat basis(1, 1);
    fmpq_set_si(fmpq_mat_entry(basis.raw(), 0, 0), 1, 1);
    silex::Order base_order = silex::Order::from_basis(
            field, sflint::FmpqMatConstRef(basis));
    assert(base_order.is_defined());
    silex::Order order(field);
    assert(order.maximal_order(base_order));
    assert(order.is_maximal());

    silex::OrderUnitGroup units;
    assert(units.compute(order));
    silex::ClassGroupContext context(order);

    sflint::Fmpz ell;
    assert(set_fmpz_si(ell, 2));
    silex::detail::RelationSaturationCandidateFilter filter;
    filter.available = true;
    assert(silex::detail::relation_saturation_candidate_filter_start(
            filter, context, units, true, sflint::FmpzConstRef(ell)));
    assert(filter.started);
    assert(!filter.available);
    assert(silex::detail::relation_saturation_candidate_filter_grow(filter));
    assert(filter.stacked_prime_count == 0);
    return 0;
}

// The word-size degree-one quotient-log row equals the exact fmpz row, and
// fails in the same cases.  In Q(theta), theta^2 = theta - 6, the prime
// q = 13 = 1 mod 3 has the degree-one root 9; the inputs have negative
// exponents and rational coefficients.
int test_degree_one_quotient_log_row_word_size_matches_general() {
    silex::NumberField field = shifted_quadratic_field(-1, 6);
    auto element = [&field](slong c0, slong c1, slong den) {
        sflint::FmpqPoly poly;
        sflint::fmpq_poly_zero(poly);
        sflint::fmpq_poly_set_coeff_si(poly, 0, c0);
        sflint::fmpq_poly_set_coeff_si(poly, 1, c1);
        fmpq_poly_scalar_div_si(poly.raw(), poly.raw(), den);
        silex::Element out(field);
        assert(out.set_fmpq_poly(sflint::FmpqPolyConstRef(poly)));
        return out;
    };
    auto factored = [&field](std::vector<silex::FactoredElement>& out,
                             const silex::Element& a, slong ea,
                             const silex::Element& b, slong eb) {
        silex::FactoredElement value(field);
        assert(value.one());
        assert(value.push(a, ea));
        assert(value.push(b, eb));
        out.push_back(std::move(value));
    };

    std::vector<silex::FactoredElement> inputs;
    factored(inputs, element(1, 1, 2), -3, element(3, 0, 1), 1);
    factored(inputs, element(0, 1, 1), 2, element(-5, 1, 1), -1);
    factored(inputs, element(7, 0, 5), 1, element(2, 3, 7), -2);

    sflint::Fmpz q;
    sflint::Fmpz root;
    assert(set_fmpz_si(q, 13));
    assert(set_fmpz_si(root, 9));
    sflint::FmpzMat general(0, 0);
    sflint::FmpzMat word(0, 0);
    assert(silex::detail::degree_one_quotient_log_row_general(
            general, inputs, sflint::FmpzConstRef(q),
            sflint::FmpzConstRef(root), 3));
    assert(silex::detail::degree_one_quotient_log_row_word_size(
            word, inputs, sflint::FmpzConstRef(q),
            sflint::FmpzConstRef(root), 3));
    assert(sflint::fmpz_mat_ncols(sflint::FmpzMatConstRef(word)) == 3);
    assert(sflint::fmpz_mat_equal(sflint::FmpzMatConstRef(general),
                                  sflint::FmpzMatConstRef(word)));
    bool nonzero = false;
    for (slong j = 0; j < 3; ++j) {
        nonzero = nonzero ||
                  !sflint::fmpz_is_zero(sflint::fmpz_mat_entry(
                          sflint::FmpzMatConstRef(word), 0, j));
    }
    assert(nonzero);

    // q divides a coefficient denominator, or a factor vanishes at the root:
    // both paths fail.
    std::vector<silex::FactoredElement> bad_denominator;
    factored(bad_denominator, element(0, 1, 13), -1, element(3, 0, 1), 1);
    std::vector<silex::FactoredElement> zero_value;
    factored(zero_value, element(-9, 1, 1), -2, element(3, 0, 1), 1);
    for (const auto* bad : {&bad_denominator, &zero_value}) {
        assert(!silex::detail::degree_one_quotient_log_row_general(
                general, *bad, sflint::FmpzConstRef(q),
                sflint::FmpzConstRef(root), 3));
        assert(!silex::detail::degree_one_quotient_log_row_word_size(
                word, *bad, sflint::FmpzConstRef(q),
                sflint::FmpzConstRef(root), 3));
    }
    return 0;
}

// The saturation candidate search skips an auxiliary prime q that divides
// lc(f) * disc(f) when the defining polynomial f is not monic integral.  In
// K = Q(theta), 3 theta^2 = 7 q0^2 with q0 = next_prime(2^60), the roots of f
// modulo q0 do not give degree-one primes: f = 3 x^2 mod q0, and the root 0
// would read 21 = (3 theta / q0)^2 as the non-square 21 mod q0 (q0 is inert in
// Q(sqrt(21))).  The search must not use q0, so the true square 21 stays in
// the candidate space.
int test_saturation_candidates_skip_bad_prime_of_nonmonic_polynomial() {
    sflint::Fmpz q0;
    fmpz_one(q0.raw());
    fmpz_mul_2exp(q0.raw(), q0.raw(), 60);
    sflint::fmpz_nextprime(sflint::FmpzRef(q0), sflint::FmpzConstRef(q0));
    sflint::Fmpz small;
    assert(set_fmpz_si(small, 21));
    assert(fmpz_jacobi(small.raw(), q0.raw()) == -1);
    assert(set_fmpz_si(small, -1));
    assert(fmpz_jacobi(small.raw(), q0.raw()) == 1);

    sflint::FmpqPoly polynomial;
    sflint::fmpq_poly_zero(polynomial);
    sflint::Fmpz c0;
    fmpz_mul(c0.raw(), q0.raw(), q0.raw());
    fmpz_mul_si(c0.raw(), c0.raw(), -7);
    fmpq_poly_set_coeff_fmpz(polynomial.raw(), 0, c0.raw());
    sflint::fmpq_poly_set_coeff_si(polynomial, 2, 3);
    silex::NumberField field = silex::test::field_by_polynomial(
            sflint::FmpqPolyConstRef(polynomial));
    // Z[s] with s = 3 theta / q0, s^2 = 21, in theta coordinates.
    sflint::FmpqMat basis(2, 2);
    fmpq_mat_zero(basis.raw());
    fmpq_set_si(fmpq_mat_entry(basis.raw(), 0, 0), 1, 1);
    fmpz_set_ui(fmpq_mat_entry_num(basis.raw(), 1, 1), 3);
    fmpz_set(fmpq_mat_entry_den(basis.raw(), 1, 1), q0.raw());
    silex::Order input = silex::Order::from_basis(
            field, sflint::FmpqMatConstRef(basis));
    assert(input.is_defined());
    silex::Order order(field);
    assert(order.maximal_order(input));
    assert(order.is_maximal());

    silex::Element value(field);
    assert(value.set_si(21));
    silex::FactoredElement relation(field);
    assert(relation.one());
    assert(relation.push(value, 1));
    std::vector<silex::FactoredElement> relations;
    relations.push_back(std::move(relation));

    // Inputs (21, -1): the field torsion generator is appended for ell = 2.
    sflint::FmpzMat candidates(0, 0);
    slong auxiliary_prime_count = 0;
    assert(silex::detail::saturation_candidates_from_relations_from_prime(
            candidates, auxiliary_prime_count, relations, order, 2, 100.0,
            sflint::FmpzConstRef(q0), 1));
    assert(auxiliary_prime_count == 1);
    const slong rows = sflint::fmpz_mat_nrows(
            sflint::FmpzMatConstRef(candidates));
    const slong cols = sflint::fmpz_mat_ncols(
            sflint::FmpzMatConstRef(candidates));
    assert(rows == 2);

    // (1, 0) lies in the column span modulo 2.
    nmod_mat_t span;
    nmod_mat_t augmented;
    nmod_mat_init(span, rows, cols, 2);
    nmod_mat_init(augmented, rows, cols + 1, 2);
    for (slong i = 0; i < rows; ++i) {
        for (slong j = 0; j < cols; ++j) {
            const ulong entry = fmpz_fdiv_ui(
                    sflint::fmpz_mat_entry(
                            sflint::FmpzMatConstRef(candidates), i, j)
                            .raw(),
                    2);
            nmod_mat_set_entry(span, i, j, entry);
            nmod_mat_set_entry(augmented, i, j, entry);
        }
    }
    nmod_mat_set_entry(augmented, 0, cols, 1);
    nmod_mat_set_entry(augmented, 1, cols, 0);
    const slong span_rank = nmod_mat_rank(span);
    const slong augmented_rank = nmod_mat_rank(augmented);
    nmod_mat_clear(augmented);
    nmod_mat_clear(span);
    assert(span_rank == augmented_rank);
    return 0;
}

// A defining polynomial with non-trivial content, f = q0 (x^2 - 21), has the
// integer numerator f itself.  q0 divides its content, so f is zero modulo q0
// and the root search would abort on it; the search must reject q0 and go on
// to the next prime q1.  21 is a nonresidue modulo q1 and a residue modulo the
// prime q2 after it, so q1 has no degree-one prime and q2 has two: the search
// from q0 must match the search from q1 and not the one from q2.
int test_saturation_candidates_skip_content_prime_of_nonmonic_polynomial() {
    sflint::Fmpz q0;
    fmpz_one(q0.raw());
    fmpz_mul_2exp(q0.raw(), q0.raw(), 60);
    sflint::fmpz_nextprime(sflint::FmpzRef(q0), sflint::FmpzConstRef(q0));

    sflint::FmpqPoly polynomial;
    sflint::fmpq_poly_zero(polynomial);
    sflint::Fmpz c0;
    fmpz_mul_si(c0.raw(), q0.raw(), -21);
    fmpq_poly_set_coeff_fmpz(polynomial.raw(), 0, c0.raw());
    fmpq_poly_set_coeff_fmpz(polynomial.raw(), 2, q0.raw());
    silex::NumberField field = silex::test::field_by_polynomial(
            sflint::FmpqPolyConstRef(polynomial));
    // Maximal order Z[(1 + theta) / 2], theta^2 = 21.
    sflint::FmpqMat basis(2, 2);
    fmpq_mat_zero(basis.raw());
    fmpq_set_si(fmpq_mat_entry(basis.raw(), 0, 0), 1, 1);
    fmpq_set_si(fmpq_mat_entry(basis.raw(), 1, 0), 1, 2);
    fmpq_set_si(fmpq_mat_entry(basis.raw(), 1, 1), 1, 2);
    silex::Order input = silex::Order::from_basis(
            field, sflint::FmpqMatConstRef(basis));
    assert(input.is_defined());
    silex::Order order(field);
    assert(order.maximal_order(input));
    assert(order.is_maximal());

    silex::Element value(field);
    assert(value.set_si(21));
    silex::FactoredElement relation(field);
    assert(relation.one());
    assert(relation.push(value, 1));
    std::vector<silex::FactoredElement> relations;
    relations.push_back(std::move(relation));

    sflint::Fmpz q1;
    sflint::Fmpz q2;
    sflint::Fmpz twenty_one;
    sflint::fmpz_nextprime(sflint::FmpzRef(q1), sflint::FmpzConstRef(q0));
    sflint::fmpz_nextprime(sflint::FmpzRef(q2), sflint::FmpzConstRef(q1));
    fmpz_set_si(twenty_one.raw(), 21);
    assert(fmpz_jacobi(twenty_one.raw(), q1.raw()) == -1);
    assert(fmpz_jacobi(twenty_one.raw(), q2.raw()) == 1);

    sflint::FmpzMat candidates(0, 0);
    slong auxiliary_prime_count = 0;
    silex::detail::SaturationCandidateSearchResult search;
    assert(silex::detail::saturation_candidates_from_relations_from_prime(
            candidates, auxiliary_prime_count, relations, order, 2, 100.0,
            sflint::FmpzConstRef(q0), 1, &search));
    assert(auxiliary_prime_count == 1);
    assert(search.auxiliary_prime_count == 1);
    assert(search.degree_one_prime_count == 0);

    sflint::FmpzMat q1_candidates(0, 0);
    slong q1_count = 0;
    silex::detail::SaturationCandidateSearchResult q1_search;
    assert(silex::detail::saturation_candidates_from_relations_from_prime(
            q1_candidates, q1_count, relations, order, 2, 100.0,
            sflint::FmpzConstRef(q1), 1, &q1_search));
    assert(q1_count == 1 && q1_search.degree_one_prime_count == 0);
    assert(sflint::fmpz_mat_equal(candidates, q1_candidates));

    sflint::FmpzMat q2_candidates(0, 0);
    slong q2_count = 0;
    silex::detail::SaturationCandidateSearchResult q2_search;
    assert(silex::detail::saturation_candidates_from_relations_from_prime(
            q2_candidates, q2_count, relations, order, 2, 100.0,
            sflint::FmpzConstRef(q2), 1, &q2_search));
    assert(q2_count == 1 && q2_search.degree_one_prime_count == 2);
    return 0;
}

// f = x^2 - 605, theta = 11 sqrt(5): Z[theta] has index 22 in the maximal
// order Z[(1 + sqrt(5)) / 2], whose discriminant is 5.  The auxiliary prime 11
// splits in Q(sqrt(5)) but divides the equation-order index, so the search
// from 11 rejects it and uses the inert prime 13: it must match the search
// from 13 and find no degree-one prime.  The split prime 19 does give two.
int test_saturation_candidates_skip_equation_order_index_divisor() {
    sflint::FmpqPoly polynomial;
    sflint::fmpq_poly_zero(polynomial);
    fmpq_poly_set_coeff_si(polynomial.raw(), 0, -605);
    fmpq_poly_set_coeff_si(polynomial.raw(), 2, 1);
    silex::NumberField field = silex::test::field_by_polynomial(
            sflint::FmpqPolyConstRef(polynomial));
    // Maximal order Z[(1 + theta / 11) / 2].
    sflint::FmpqMat basis(2, 2);
    fmpq_mat_zero(basis.raw());
    fmpq_set_si(fmpq_mat_entry(basis.raw(), 0, 0), 1, 1);
    fmpq_set_si(fmpq_mat_entry(basis.raw(), 1, 0), 1, 2);
    fmpq_set_si(fmpq_mat_entry(basis.raw(), 1, 1), 1, 22);
    silex::Order input = silex::Order::from_basis(
            field, sflint::FmpqMatConstRef(basis));
    assert(input.is_defined());
    silex::Order order(field);
    assert(order.maximal_order(input));
    assert(order.is_maximal());

    std::vector<silex::FactoredElement> relations;
    for (slong v : {-1, 2}) {
        silex::Element value(field);
        assert(value.set_si(v));
        silex::FactoredElement relation(field);
        assert(relation.one());
        assert(relation.push(value, 1));
        relations.push_back(std::move(relation));
    }

    auto search_from = [&](slong start, sflint::FmpzMat& candidates,
                           silex::detail::SaturationCandidateSearchResult&
                                   search) noexcept {
        sflint::Fmpz q;
        fmpz_set_si(q.raw(), start);
        slong auxiliary_prime_count = 0;
        const bool ok =
                silex::detail::saturation_candidates_from_relations_from_prime(
                        candidates, auxiliary_prime_count, relations, order, 2,
                        100.0, sflint::FmpzConstRef(q), 1, &search);
        assert(!ok || auxiliary_prime_count == 1);
        return ok;
    };

    sflint::FmpzMat candidates(0, 0);
    silex::detail::SaturationCandidateSearchResult search;
    assert(search_from(11, candidates, search));
    assert(search.auxiliary_prime_count == 1);
    assert(search.degree_one_prime_count == 0);

    sflint::FmpzMat next_candidates(0, 0);
    silex::detail::SaturationCandidateSearchResult next_search;
    assert(search_from(13, next_candidates, next_search));
    assert(next_search.degree_one_prime_count == 0);
    assert(sflint::fmpz_mat_equal(candidates, next_candidates));

    sflint::FmpzMat split_candidates(0, 0);
    silex::detail::SaturationCandidateSearchResult split_search;
    assert(search_from(19, split_candidates, split_search));
    assert(split_search.degree_one_prime_count == 2);
    return 0;
}

// A defining polynomial with non-integral coefficients, f = 2 (x^2 - 21) / 3:
// its integer numerator 2 x^2 - 42 keeps the content 2 and theta^2 = 21, as for
// the integral presentation x^2 - 21.  The search reads the degree-one primes
// from the roots of the numerator, so it gives the same auxiliary primes,
// degree-one primes and candidate space as the integral presentation instead
// of failing.
int test_saturation_candidates_accept_nonintegral_polynomial() {
    sflint::Fmpz q0;
    fmpz_one(q0.raw());
    fmpz_mul_2exp(q0.raw(), q0.raw(), 60);
    sflint::fmpz_nextprime(sflint::FmpzRef(q0), sflint::FmpzConstRef(q0));

    // theta_scale is 1 for theta^2 = 21 and 3 for theta^2 = 7/3 (so that
    // 3 theta = sqrt(21)); the same maximal order Z[(1 + sqrt(21)) / 2].
    auto search_from = [&](sflint::FmpqPolyConstRef polynomial,
                              slong theta_scale,
                              sflint::FmpzConstRef start,
                              sflint::FmpzMat& candidates,
                              silex::detail::SaturationCandidateSearchResult&
                                      search) noexcept {
        silex::NumberField field =
                silex::test::field_by_polynomial(polynomial);
        // Maximal order Z[(1 + sqrt(21)) / 2].
        sflint::FmpqMat basis(2, 2);
        fmpq_mat_zero(basis.raw());
        fmpq_set_si(fmpq_mat_entry(basis.raw(), 0, 0), 1, 1);
        fmpq_set_si(fmpq_mat_entry(basis.raw(), 1, 0), 1, 2);
        fmpq_set_si(fmpq_mat_entry(basis.raw(), 1, 1), theta_scale, 2);
        silex::Order input = silex::Order::from_basis(
                field, sflint::FmpqMatConstRef(basis));
        assert(input.is_defined());
        silex::Order order(field);
        assert(order.maximal_order(input));
        assert(order.is_maximal());

        // 21 = sqrt(21)^2 is a square; -1 and 7 are not.
        std::vector<silex::FactoredElement> relations;
        for (slong v : {21, -1, 7}) {
            silex::Element value(field);
            assert(value.set_si(v));
            silex::FactoredElement relation(field);
            assert(relation.one());
            assert(relation.push(value, 1));
            relations.push_back(std::move(relation));
        }
        slong auxiliary_prime_count = 0;
        return silex::detail::saturation_candidates_from_relations_from_prime(
                candidates, auxiliary_prime_count, relations, order, 2, 100.0,
                start, 8, &search);
    };
    auto search_from_q0 = [&](sflint::FmpqPolyConstRef polynomial,
                              sflint::FmpzMat& candidates,
                              silex::detail::SaturationCandidateSearchResult&
                                      search) noexcept {
        return search_from(polynomial, 1, sflint::FmpzConstRef(q0),
                           candidates, search);
    };

    sflint::FmpqPoly integral;
    sflint::fmpq_poly_zero(integral);
    fmpq_poly_set_coeff_si(integral.raw(), 0, -21);
    fmpq_poly_set_coeff_si(integral.raw(), 2, 1);
    sflint::FmpqPoly nonintegral;
    fmpq_poly_scalar_mul_si(nonintegral.raw(), integral.raw(), 2);
    fmpq_poly_scalar_div_si(nonintegral.raw(), nonintegral.raw(), 3);
    assert(!fmpz_is_one(nonintegral.raw()->den));

    sflint::FmpzMat expected(0, 0);
    silex::detail::SaturationCandidateSearchResult expected_search;
    assert(search_from_q0(sflint::FmpqPolyConstRef(integral), expected,
                          expected_search));
    assert(expected_search.auxiliary_prime_count == 8);
    assert(expected_search.degree_one_prime_count > 0);

    sflint::FmpzMat candidates(0, 0);
    silex::detail::SaturationCandidateSearchResult search;
    assert(search_from_q0(sflint::FmpqPolyConstRef(nonintegral), candidates,
                          search));
    assert(search.auxiliary_prime_count ==
           expected_search.auxiliary_prime_count);
    assert(search.degree_one_prime_count ==
           expected_search.degree_one_prime_count);
    assert(search.quotient_log_row_count ==
           expected_search.quotient_log_row_count);
    assert(sflint::fmpz_mat_equal(candidates, expected));

    // The content prime 5 of the numerator of 5 (x^2 - 21) / 7 is skipped
    // when the search starts there (5 is neither an index divisor nor a
    // divisor of disc(O) = 21, and splits in Q(sqrt(21))).  It gives the
    // candidates of the integral presentation started at the next prime 11
    // (7 divides the discriminant in both).
    sflint::Fmpz five;
    sflint::Fmpz eleven;
    fmpz_set_si(five.raw(), 5);
    fmpz_set_si(eleven.raw(), 11);
    sflint::FmpqPoly content_fraction;
    fmpq_poly_scalar_mul_si(content_fraction.raw(), integral.raw(), 5);
    fmpq_poly_scalar_div_si(content_fraction.raw(), content_fraction.raw(), 7);
    assert(!fmpz_is_one(content_fraction.raw()->den));
    sflint::FmpzMat content_expected(0, 0);
    silex::detail::SaturationCandidateSearchResult content_expected_search;
    assert(search_from(sflint::FmpqPolyConstRef(integral), 1,
                       sflint::FmpzConstRef(eleven), content_expected,
                       content_expected_search));
    assert(content_expected_search.auxiliary_prime_count == 8);
    assert(content_expected_search.degree_one_prime_count > 0);
    sflint::FmpzMat content_candidates(0, 0);
    silex::detail::SaturationCandidateSearchResult content_search;
    assert(search_from(sflint::FmpqPolyConstRef(content_fraction), 1,
                       sflint::FmpzConstRef(five), content_candidates,
                       content_search));
    assert(content_search.auxiliary_prime_count == 8);
    assert(content_search.degree_one_prime_count ==
           content_expected_search.degree_one_prime_count);
    assert(content_search.quotient_log_row_count ==
           content_expected_search.quotient_log_row_count);
    assert(sflint::fmpz_mat_equal(content_candidates, content_expected));

    // A non-monic primitive part with a denominator, (3 x^2 - 7) / 5 against
    // 3 x^2 - 7: theta^2 = 7/3, so sqrt(21) = 3 theta, the same field.
    sflint::FmpqPoly primitive;
    sflint::fmpq_poly_zero(primitive);
    fmpq_poly_set_coeff_si(primitive.raw(), 0, -7);
    fmpq_poly_set_coeff_si(primitive.raw(), 2, 3);
    sflint::FmpqPoly primitive_fraction;
    fmpq_poly_scalar_div_si(primitive_fraction.raw(), primitive.raw(), 5);
    assert(!fmpz_is_one(primitive_fraction.raw()->den));
    sflint::FmpzMat primitive_expected(0, 0);
    silex::detail::SaturationCandidateSearchResult primitive_expected_search;
    assert(search_from(sflint::FmpqPolyConstRef(primitive), 3,
                       sflint::FmpzConstRef(q0), primitive_expected,
                       primitive_expected_search));
    assert(primitive_expected_search.auxiliary_prime_count == 8);
    assert(primitive_expected_search.degree_one_prime_count > 0);
    sflint::FmpzMat primitive_candidates(0, 0);
    silex::detail::SaturationCandidateSearchResult primitive_search;
    assert(search_from(sflint::FmpqPolyConstRef(primitive_fraction), 3,
                       sflint::FmpzConstRef(q0), primitive_candidates,
                       primitive_search));
    assert(primitive_search.auxiliary_prime_count == 8);
    assert(primitive_search.degree_one_prime_count ==
           primitive_expected_search.degree_one_prime_count);
    assert(primitive_search.quotient_log_row_count ==
           primitive_expected_search.quotient_log_row_count);
    assert(sflint::fmpz_mat_equal(primitive_candidates,
                                  primitive_expected));
    return 0;
}

// Index-bounded saturation (the internal class/unit validation pass) clears
// the primes of a bound on h_cand / h.  Clearing them proves saturation only
// when the bound holds unconditionally; with a GRH-conditional bound the
// status stays below `verified` unless verified ell-records cover every
// p | h_cand.  Q(sqrt(-23)) has h = 3; the relations below give h_cand = 6,
// so the bound 2 = h_cand / h is cleared and h_cand becomes 3, which no
// ell-local proof covers.
int test_relation_saturation_index_bounded_status_needs_unconditional_bound() {
    silex::NumberField field = shifted_quadratic_field(-1, 6);
    silex::Order equation = silex::test::equation_order(field);
    silex::Order order(field);
    assert(order.maximal_order(equation));
    assert(order.is_maximal());

    silex::OrderUnitGroup units;
    assert(units.compute(order));
    assert(units.certification_status() == silex::CertificationMode::proven);

    auto prepare_context = [&](silex::ClassGroupContext& context) noexcept {
        prepare_minus_23_index_two_candidate(context, order);
    };

    sflint::Fmpz index_bound;
    sflint::Fmpz aux_bound;
    assert(set_fmpz_si(index_bound, 2));
    assert(set_fmpz_si(aux_bound, 101));
    for (const bool unconditional : {false, true}) {
        silex::ClassGroupContext context;
        prepare_context(context);
        bool changed = false;
        bool saturated = false;
        assert(CertificationAccess::
                       saturate_relations_for_index_bound_with_units(
                               changed, saturated, context, units,
                               sflint::FmpzConstRef(index_bound),
                               unconditional,
                               sflint::FmpzConstRef(aux_bound), 4, 8));
        // The bounded search cleared ell = 2 from h_cand.
        assert(changed);
        assert(saturated);
        sflint::Fmpz order_out;
        assert(context.order(sflint::FmpzRef(order_out)));
        assert(sflint::fmpz_equal_si(order_out, 3));
        assert(context.relation_saturation_record_count() == 1);
        assert(context.relation_saturation_status() ==
               (unconditional ? silex::ProofState::verified
                              : silex::ProofState::unavailable));
        assert(context.certification_status() ==
               silex::CertificationMode::unknown);
    }
    return 0;
}

// The validation pass treats the exact imaginary-quadratic index as an
// unconditional bound exactly when factor-base generation is verified up to
// the required bound, whatever the request.  On the h_cand = 6, h = 3
// candidate above, clearing ell = 2 gives `verified` when generation is
// checked to the required bound, under a grh request as under a proven one,
// and `unavailable` when it is not checked, under either request.
int test_validation_exact_index_saturation_status_follows_generation() {
    silex::NumberField field = shifted_quadratic_field(-1, 6);
    silex::Order equation = silex::test::equation_order(field);
    silex::Order order(field);
    assert(order.maximal_order(equation));
    assert(order.is_maximal());

    silex::OrderUnitGroup units;
    assert(units.compute(order));
    assert(units.certification_status() == silex::CertificationMode::proven);

    sflint::Fmpz index_bound;
    assert(set_fmpz_si(index_bound, 2));
    for (const silex::CertificationMode requested :
         {silex::CertificationMode::grh, silex::CertificationMode::proven}) {
        for (const bool check_generation : {false, true}) {
            silex::ClassGroupContext context;
            prepare_minus_23_index_two_candidate(context, order);
            if (check_generation) {
                sflint::Fmpz required_bound;
                assert(context.factor_base_generation_bound(
                        sflint::FmpzRef(required_bound)));
                assert(context.check_factor_base_generation_bound(
                        sflint::FmpzConstRef(required_bound)));
            }
            assert(context.factor_base_generation_checked_status() ==
                   (check_generation ? silex::ProofState::verified
                                     : silex::ProofState::not_checked));

            silex::ClassGroupComputeOptions options;
            options.requested_certification = requested;
            options.max_relations = 64;
            bool changed = false;
            assert(silex::detail::saturate_candidate_class_relations_with_units(
                    changed, context, units, options,
                    sflint::FmpzConstRef(index_bound), true));
            assert(changed);
            sflint::Fmpz order_out;
            assert(context.order(sflint::FmpzRef(order_out)));
            assert(sflint::fmpz_equal_si(order_out, 3));
            assert(context.relation_saturation_status() ==
                   (check_generation ? silex::ProofState::verified
                                     : silex::ProofState::unavailable));
            assert(context.certification_status() ==
                   silex::CertificationMode::unknown);
        }
    }
    return 0;
}

int test_relation_saturation_index_bound_with_units_degree_one() {
    silex::NumberField field = degree_one_field();
    silex::Order order;
    order = silex::test::equation_order(field);

    auto prepare_context = [&](silex::ClassGroupContext& context) noexcept {
        sflint::Fmpz bound;
        assert(set_fmpz_si(bound, 2));
        context = silex::ClassGroupContext(order);
        assert(context.is_defined());
        assert(context.build_factor_base(sflint::FmpzConstRef(bound)));

        const silex::FactorBase* base = context.factor_base();
        assert(base != nullptr);
        silex::Relation relation(*base);
        silex::Element alpha(field);
        assert(alpha.set_si(-2));
        assert(relation.set_generator(alpha));
        assert(context.append_relation(relation));
        assert(context.publish_presentation());
        assert(context.has_presentation());
        assert(context.invariant_count() == 0);

        sflint::Fmpz required_bound;
        assert(context.factor_base_generation_bound(
                sflint::FmpzRef(required_bound)));
        assert(context.check_factor_base_generation_bound(
                sflint::FmpzConstRef(required_bound)));
    };

    silex::OrderUnitGroup units;
    assert(units.compute(order));

    sflint::Fmpz index_bound;
    sflint::Fmpz aux_bound;
    assert(set_fmpz_si(aux_bound, 31));

    silex::ClassGroupContext invalid_context;
    prepare_context(invalid_context);
    assert(invalid_context.try_certify_with_units(
            units, silex::CertificationMode::unknown, 80));
    assert(set_fmpz_si(index_bound, 1));
    assert(!CertificationAccess::
                   try_prove_relation_saturation_index_bound_with_units(
                           invalid_context, units, sflint::FmpzConstRef(index_bound),
                           sflint::FmpzConstRef(aux_bound)));
    assert(invalid_context.relation_saturation_status() ==
           silex::ProofState::not_checked);

    // Over Q (h_cand = 1, w = 2, unit rank 0) the primes 3 and 5 below the
    // bound 6 have target rank 0: they divide neither h_cand nor w, so the
    // index argument proves them with nothing to check.  Each records a
    // verified ell-local proof with rank 0 and target 0, and ell = 2 is
    // proved through the torsion.
    silex::ClassGroupContext rank_zero_context;
    prepare_context(rank_zero_context);
    assert(rank_zero_context.try_certify_with_units(
            units, silex::CertificationMode::unknown, 80));
    assert(set_fmpz_si(index_bound, 6));
    assert(CertificationAccess::
                   try_prove_relation_saturation_index_bound_with_units(
                           rank_zero_context, units, sflint::FmpzConstRef(index_bound),
                           sflint::FmpzConstRef(aux_bound)));
    assert(rank_zero_context.relation_saturation_status() ==
           silex::ProofState::verified);
    assert(rank_zero_context.relation_saturation_record_count() == 3);
    assert(rank_zero_context.certification_status() ==
           silex::CertificationMode::proven);
    for (const slong small_ell : {3, 5}) {
        sflint::Fmpz ell;
        assert(set_fmpz_si(ell, small_ell));
        silex::ProofState proof_status = silex::ProofState::not_checked;
        slong rank = -1;
        slong target_rank = -1;
        slong local_primes = -1;
        assert(CertificationAccess::relation_saturation_proof_record(
                rank_zero_context, sflint::FmpzConstRef(ell), proof_status,
                rank, target_rank, local_primes));
        assert(proof_status == silex::ProofState::verified);
        assert(rank == 0);
        assert(target_rank == 0);
        assert(local_primes == 0);
    }

    silex::ClassGroupContext proven_context;
    prepare_context(proven_context);
    assert(proven_context.try_certify_with_units(
            units, silex::CertificationMode::unknown, 80));
    assert(set_fmpz_si(index_bound, 2));
    assert(CertificationAccess::
                   try_prove_relation_saturation_index_bound_with_units(
                           proven_context, units, sflint::FmpzConstRef(index_bound),
                           sflint::FmpzConstRef(aux_bound)));
    assert(proven_context.relation_saturation_status() ==
           silex::ProofState::verified);
    assert(proven_context.relation_saturation_record_count() == 1);
    assert(proven_context.certification_status() ==
           silex::CertificationMode::proven);

    sflint::Fmpz record_ell;
    silex::ProofState status = silex::ProofState::not_checked;
    assert(proven_context.relation_saturation_record(
            sflint::FmpzRef(record_ell), status, 0));
    assert(sflint::fmpz_equal_si(record_ell, 2));
    assert(status == silex::ProofState::verified);
    assert(proven_context.try_certify_with_units(
            units, silex::CertificationMode::proven, 80));

    return 0;
}

// Q(sqrt(-23)) has class number 3.  With the factor base of the primes above
// 2 and the relations 2 and ((3 + sqrt(-23))/2)^k, the candidate order is 3k.
// For k = 3 the candidate 9 is unsaturated at 3, so no sequence of saturation
// proofs that omits ell = 3 may certify it.
void prepare_minus_23_candidate(silex::ClassGroupContext& context,
                                const silex::Order& maximal,
                                slong beta_power,
                                slong expected_order,
                                bool check_generation = true) noexcept {
    const silex::NumberField* field = maximal.parent();
    assert(field != nullptr);
    sflint::Fmpz bound;
    assert(silex::factor_base_class_group_bound(sflint::FmpzRef(bound),
                                                maximal));
    context = silex::ClassGroupContext(maximal);
    assert(context.build_factor_base(sflint::FmpzConstRef(bound)));

    const silex::FactorBase* base = context.factor_base();
    assert(base != nullptr);
    silex::Element two(*field);
    silex::Element half(*field);
    silex::Element beta(*field);
    silex::Element beta_power_element(*field);
    assert(two.set_si(2));
    assert(half.set_si_over_si(1, 2));
    assert(beta.gen());
    assert(beta.add_si(beta, 3));
    assert(beta.multiply(beta, half));
    sflint::Fmpz exponent;
    assert(set_fmpz_si(exponent, beta_power));
    assert(beta_power_element.pow_fmpz(beta, sflint::FmpzConstRef(exponent)));

    silex::Relation two_relation(*base);
    assert(two_relation.set_generator(two));
    assert(context.append_relation(two_relation));
    silex::Relation beta_relation(*base);
    assert(beta_relation.set_generator(beta_power_element));
    assert(context.append_relation(beta_relation));
    assert(context.publish_presentation());

    sflint::Fmpz order_out;
    assert(context.order(sflint::FmpzRef(order_out)));
    assert(sflint::fmpz_equal_si(order_out, expected_order));
    if (!check_generation) {
        return;
    }

    sflint::Fmpz required_bound;
    assert(context.factor_base_generation_bound(
            sflint::FmpzRef(required_bound)));
    assert(context.check_factor_base_generation_bound(
            sflint::FmpzConstRef(required_bound)));
}

// A failed exact imaginary-quadratic certification leaves the
// factor-base generation check exactly as it found it.  With h_cand = 9 and
// the exact class number 3 the route runs the generation check and then
// rejects the candidate, so the check it ran must be rolled back.
int test_exact_order_certification_failure_restores_generation_check() {
    silex::NumberField field = quadratic_field(-23);
    silex::Order equation = silex::test::equation_order(field);
    silex::Order maximal(field);
    assert(maximal.maximal_order(equation));

    silex::ClassGroupContext context;
    prepare_minus_23_candidate(context, maximal, 3, 9, false);
    assert(context.factor_base_generation_status() ==
           silex::ProofState::verified);
    assert(context.factor_base_generation_checked_status() ==
           silex::ProofState::not_checked);
    assert(context.factor_base_generation_record_count() == 0);

    sflint::Fmpz discriminant;
    sflint::Fmpz exact_order;
    sflint::Fmpz checked_bound;
    assert(set_fmpz_si(discriminant, -23));
    assert(set_fmpz_si(exact_order, 3));
    assert(!CertificationAccess::
                   try_certify_imaginary_quadratic_from_exact_order(
                           context, silex::CertificationMode::proven,
                           sflint::FmpzConstRef(discriminant),
                           sflint::FmpzConstRef(exact_order)));
    assert(context.certification_status() ==
           silex::CertificationMode::unknown);
    assert(context.factor_base_generation_checked_status() ==
           silex::ProofState::not_checked);
    assert(!context.factor_base_generation_checked_bound(
            sflint::FmpzRef(checked_bound)));
    assert(sflint::fmpz_equal_si(checked_bound, 0));
    assert(context.factor_base_generation_record_count() == 0);
    assert(context.relation_saturation_status() ==
           silex::ProofState::not_checked);
    assert(context.relation_saturation_record_count() == 0);

    return 0;
}

// A real quadratic order (x^2 - x - 25000000, D = 100000001, h_cand = 720)
// whose ell-local saturation proofs are decided by auxiliary primes above
// 31: one proven try_certify_with_units call, whose saturation scan runs to
// the first-site bound 2048, succeeds on the relations of a proven
// computation, with the records of ell = 2, 3, 5.  With the scan bound 31
// the call fails.  The relation lattice is kept and only the certification
// metadata is reset, so the call is the first proof.
int test_quadratic_first_site_saturation_decides_above_31() {
    sflint::FmpqPoly polynomial;
    sflint::fmpq_poly_zero(polynomial);
    sflint::fmpq_poly_set_coeff_si(polynomial, 0, -25000000);
    sflint::fmpq_poly_set_coeff_si(polynomial, 1, -1);
    sflint::fmpq_poly_set_coeff_si(polynomial, 2, 1);
    silex::NumberField field = silex::test::field_by_polynomial(
            sflint::FmpqPolyConstRef(polynomial));
    silex::Order equation = silex::test::equation_order(field);
    silex::Order maximal(field);
    assert(maximal.maximal_order(equation));

    silex::ClassGroupComputeOptions options;
    sflint::Fmpz bound;
    assert(silex::factor_base_class_group_bound(sflint::FmpzRef(bound),
                                                maximal));
    options.requested_certification = silex::CertificationMode::proven;
    silex::ClassGroupContext computed;
    silex::OrderUnitGroup grh_units;
    silex::detail::ClassUnitTransactionReport audit;
    assert(silex::detail::compute_class_unit_transaction(
            grh_units, computed, maximal, sflint::FmpzConstRef(bound),
            options, 128, audit));
    silex::OrderUnitGroup& units = grh_units;
    assert(units.certification_status() == silex::CertificationMode::proven);

    // Keeping a repeat of the first relation leaves the relation lattice
    // as it is and resets the certification metadata (not the factor-base
    // generation check), so the calls below are the first proofs.
    const silex::FactorBase* base = computed.factor_base();
    assert(base != nullptr);
    {
        silex::Element generator(field);
        assert(computed.relation_generator(generator, 0));
        silex::Relation relation(*base);
        assert(relation.set_generator(generator));
        bool skipped_dependent = false;
        assert(silex::detail::ClassGroupRelationSearchAccess::
                       append_search_relation(skipped_dependent, computed,
                                              relation));
    }
    assert(computed.publish_presentation());
    assert(computed.certification_status() ==
           silex::CertificationMode::unknown);
    silex::ClassGroupContext& context = computed;
    assert(context.try_certify_with_units(
            units, silex::CertificationMode::proven, 128));
    assert(context.certification_status() ==
           silex::CertificationMode::proven);
    assert(context.relation_saturation_status() ==
           silex::ProofState::verified);
    // One record per prime of h_cand = 720 = 2^4 * 3^2 * 5.
    assert(context.relation_saturation_record_count() == 3);
    const slong expected_ells[3] = {2, 3, 5};
    for (slong i = 0; i < 3; ++i) {
        sflint::Fmpz ell;
        silex::ProofState status = silex::ProofState::not_checked;
        assert(context.relation_saturation_record(sflint::FmpzRef(ell),
                                                  status, i));
        assert(sflint::fmpz_equal_si(ell, expected_ells[i]));
        assert(status == silex::ProofState::verified);
    }
    return 0;
}

int test_saturation_promotion_requires_every_class_order_prime() {
    silex::NumberField field = quadratic_field(-23);
    silex::Order equation = silex::test::equation_order(field);
    silex::Order maximal(field);
    assert(maximal.maximal_order(equation));

    silex::OrderUnitGroup units;
    assert(units.compute(maximal));
    assert(units.certification_status() == silex::CertificationMode::proven);

    sflint::Fmpz ell;
    sflint::Fmpz aux_bound;
    sflint::Fmpz index_bound;
    assert(set_fmpz_si(aux_bound, 200));

    // A failed proven request leaves every proof status untouched.  On a
    // quadratic order its saturation scan runs to a finite auxiliary prime
    // bound (2048) before any index-one selection; at 3, where the
    // candidate is unsaturated, no prime completes the rank, so the request
    // must stop at that bound and fail rather than scan without end, and
    // keep no ell-local record from the primes it did prove.
    silex::ClassGroupContext context;
    prepare_minus_23_candidate(context, maximal, 3, 9);
    assert(!context.try_certify_with_units(
            units, silex::CertificationMode::proven, 128));
    assert(context.relation_saturation_record_count() == 0);
    assert(context.certification_status() ==
           silex::CertificationMode::unknown);
    assert(context.unit_proof_status() == silex::ProofState::not_checked);
    assert(context.regulator_proof_status() ==
           silex::ProofState::not_checked);
    assert(context.analytic_class_regulator_status() ==
           silex::ProofState::not_checked);
    assert(context.relation_saturation_status() ==
           silex::ProofState::not_checked);

    assert(context.try_certify_with_units(
            units, silex::CertificationMode::unknown, 128));
    assert(context.unit_proof_status() == silex::ProofState::verified);

    // The candidate is not saturated at 3.
    assert(set_fmpz_si(ell, 3));
    assert(!context.try_prove_relation_saturation_with_units(
            units, sflint::FmpzConstRef(ell),
            sflint::FmpzConstRef(aux_bound)));
    assert(context.relation_saturation_status() ==
           silex::ProofState::not_checked);
    assert(context.relation_saturation_record_count() == 0);

    // Saturation at 2 is provable but does not cover 3 | h_cand = 9.
    assert(set_fmpz_si(ell, 2));
    assert(context.try_prove_relation_saturation_with_units(
            units, sflint::FmpzConstRef(ell),
            sflint::FmpzConstRef(aux_bound)));
    assert(context.relation_saturation_record_count() == 1);
    assert(context.relation_saturation_status() !=
           silex::ProofState::verified);
    assert(context.certification_status() ==
           silex::CertificationMode::unknown);

    assert(!context.try_certify_with_units(
            units, silex::CertificationMode::proven, 128));
    assert(context.certification_status() ==
           silex::CertificationMode::unknown);
    assert(context.relation_saturation_record_count() == 1);
    assert(context.unit_proof_status() == silex::ProofState::verified);

    // A supplied index bound below 3 does not drop the prime 3 | h_cand.
    silex::ClassGroupContext bounded;
    prepare_minus_23_candidate(bounded, maximal, 3, 9);
    assert(bounded.try_certify_with_units(
            units, silex::CertificationMode::unknown, 128));
    assert(set_fmpz_si(index_bound, 2));
    assert(!CertificationAccess::
                   try_prove_relation_saturation_index_bound_with_units(
                           bounded, units, sflint::FmpzConstRef(index_bound),
                           sflint::FmpzConstRef(aux_bound)));
    assert(bounded.certification_status() ==
           silex::CertificationMode::unknown);
    assert(bounded.relation_saturation_status() ==
           silex::ProofState::not_checked);
    assert(bounded.relation_saturation_record_count() == 0);
    assert(!bounded.try_certify_with_units(
            units, silex::CertificationMode::proven, 128));
    assert(bounded.certification_status() ==
           silex::CertificationMode::unknown);

    // The true class group h = 3 is certified by saturation at 2 and 3.
    silex::ClassGroupContext exact;
    prepare_minus_23_candidate(exact, maximal, 1, 3);
    assert(exact.try_certify_with_units(
            units, silex::CertificationMode::unknown, 128));
    assert(CertificationAccess::
                   try_prove_relation_saturation_index_bound_with_units(
                           exact, units, sflint::FmpzConstRef(index_bound),
                           sflint::FmpzConstRef(aux_bound)));
    assert(exact.certification_status() == silex::CertificationMode::proven);
    assert(exact.relation_saturation_status() == silex::ProofState::verified);
    assert(exact.relation_saturation_record_count() == 2);
    assert(exact.analytic_class_regulator_status() ==
           silex::ProofState::not_checked);

    return 0;
}

// T-010 follow-up: saturation completes ell-by-ell as each required prime is
// proven individually, not only through the one-shot index-bound helper
// exercised above.  Covers h_cand = 3 (ell = 2 then 3) and the k = 5 case
// h_cand = 15 = 3 * 5 (ell = 3 then 5).  Each low-level
// try_prove_relation_saturation_with_units call never promotes the class
// group itself (class_group.cpp:9937-9958); only a subsequent certification
// call, here the saturation-only CertificationAccess helper, does.
int test_relation_saturation_completes_prime_by_prime() {
    // h_cand = 3: Q(sqrt(-23)) has class number 3.
    {
        silex::NumberField field = quadratic_field(-23);
        silex::Order equation = silex::test::equation_order(field);
        silex::Order maximal(field);
        assert(maximal.maximal_order(equation));

        silex::OrderUnitGroup units;
        assert(units.compute(maximal));
        assert(units.certification_status() ==
               silex::CertificationMode::proven);

        silex::ClassGroupContext context;
        prepare_minus_23_candidate(context, maximal, 1, 3);
        assert(context.try_certify_with_units(
                units, silex::CertificationMode::unknown, 128));
        assert(context.unit_proof_status() == silex::ProofState::verified);

        sflint::Fmpz aux_bound;
        assert(set_fmpz_si(aux_bound, 200));
        sflint::Fmpz ell;

        // ell = 2 does not divide h_cand = 3, but is itself provable; one
        // record is not enough to complete the proof.
        assert(set_fmpz_si(ell, 2));
        assert(context.try_prove_relation_saturation_with_units(
                units, sflint::FmpzConstRef(ell),
                sflint::FmpzConstRef(aux_bound)));
        assert(context.relation_saturation_record_count() == 1);
        assert(context.relation_saturation_status() !=
               silex::ProofState::verified);
        assert(context.certification_status() ==
               silex::CertificationMode::unknown);

        // ell = 3 completes coverage of every prime dividing h_cand.
        assert(set_fmpz_si(ell, 3));
        assert(context.try_prove_relation_saturation_with_units(
                units, sflint::FmpzConstRef(ell),
                sflint::FmpzConstRef(aux_bound)));
        assert(context.relation_saturation_record_count() == 2);
        assert(context.relation_saturation_status() ==
               silex::ProofState::verified);
        // Completing the per-ell records does not itself promote the class
        // group; only a certification call does.
        assert(context.certification_status() ==
               silex::CertificationMode::unknown);
        assert(CertificationAccess::try_prove_class_order_saturation_with_units(
                context, units, sflint::FmpzConstRef(aux_bound)));
        assert(context.certification_status() ==
               silex::CertificationMode::proven);
    }

    // The k = 5 case, h_cand = 15 = 3 * 5: Q(sqrt(-239)) has class number 15
    // (cyclic).
    {
        silex::NumberField field = quadratic_field(-239);
        silex::Order equation = silex::test::equation_order(field);
        silex::Order maximal(field);
        assert(maximal.maximal_order(equation));

        silex::ClassGroupCandidateOptions options;
        options.max_candidates = 20000;
        options.max_relations = 2000;
        sflint::Fmpz factor_base_bound;
        assert(class_group_bound_at_least_two(factor_base_bound, maximal));

        silex::ClassGroupContext context;
        assert(context.compute_candidate(
                maximal, sflint::FmpzConstRef(factor_base_bound), options));
        sflint::Fmpz order_out;
        assert(context.order(sflint::FmpzRef(order_out)));
        assert(sflint::fmpz_equal_si(order_out, 15));

        sflint::Fmpz required_bound;
        assert(context.factor_base_generation_bound(
                sflint::FmpzRef(required_bound)));
        assert(context.check_factor_base_generation_bound(
                sflint::FmpzConstRef(required_bound)));

        silex::OrderUnitGroup units;
        assert(units.compute(maximal));
        assert(context.try_certify_with_units(
                units, silex::CertificationMode::unknown, 128));
        assert(context.unit_proof_status() == silex::ProofState::verified);

        sflint::Fmpz aux_bound;
        assert(set_fmpz_si(aux_bound, 200));
        sflint::Fmpz ell;

        // ell = 3 alone does not cover h_cand = 15 = 3 * 5.
        assert(set_fmpz_si(ell, 3));
        assert(context.try_prove_relation_saturation_with_units(
                units, sflint::FmpzConstRef(ell),
                sflint::FmpzConstRef(aux_bound)));
        assert(context.relation_saturation_record_count() == 1);
        assert(context.relation_saturation_status() !=
               silex::ProofState::verified);
        assert(context.certification_status() ==
               silex::CertificationMode::unknown);

        // ell = 5 completes coverage.
        assert(set_fmpz_si(ell, 5));
        assert(context.try_prove_relation_saturation_with_units(
                units, sflint::FmpzConstRef(ell),
                sflint::FmpzConstRef(aux_bound)));
        assert(context.relation_saturation_record_count() == 2);
        assert(context.relation_saturation_status() ==
               silex::ProofState::verified);
        assert(context.certification_status() ==
               silex::CertificationMode::unknown);
        assert(CertificationAccess::try_prove_class_order_saturation_with_units(
                context, units, sflint::FmpzConstRef(aux_bound)));
        assert(context.certification_status() ==
               silex::CertificationMode::proven);
    }

    return 0;
}

// The two saturation-proof entry points differ, and these differences are
// pinned here.  On Q(sqrt(-23)) with h_cand = 3:
// - The class-order path runs the factor-base generation check itself and
//   sets the unit and regulator proof states.  The index-bound path requires
//   both to be verified already and leaves them unchanged when they are not.
// - The class-order path proves only the primes dividing h_cand.  The
//   index-bound path also proves every prime up to its bound.
// - The class-order path keeps an ell that is already verified.  The
//   index-bound path proves it again by the ell-local proof.
// - A failed class-order attempt rolls back the states it set.
int test_saturation_proof_paths_differ() {
    silex::NumberField field = quadratic_field(-23);
    silex::Order equation = silex::test::equation_order(field);
    silex::Order maximal(field);
    assert(maximal.maximal_order(equation));

    silex::OrderUnitGroup units;
    assert(units.compute(maximal));
    assert(units.certification_status() == silex::CertificationMode::proven);

    sflint::Fmpz aux_bound;
    sflint::Fmpz index_bound;
    sflint::Fmpz ell;
    assert(set_fmpz_si(aux_bound, 200));
    assert(set_fmpz_si(index_bound, 2));
    silex::ProofState proof_status = silex::ProofState::not_checked;
    slong rank = -1;
    slong target_rank = -1;
    slong local_primes = -1;

    // Preconditions and the states each path sets.
    {
        silex::ClassGroupContext context;
        prepare_minus_23_candidate(context, maximal, 1, 3, false);
        assert(context.unit_proof_status() == silex::ProofState::not_checked);
        assert(context.factor_base_generation_checked_status() ==
               silex::ProofState::not_checked);

        assert(!CertificationAccess::
                       try_prove_relation_saturation_index_bound_with_units(
                               context, units,
                               sflint::FmpzConstRef(index_bound),
                               sflint::FmpzConstRef(aux_bound)));
        assert(context.unit_proof_status() == silex::ProofState::not_checked);
        assert(context.regulator_proof_status() ==
               silex::ProofState::not_checked);
        assert(context.factor_base_generation_checked_status() ==
               silex::ProofState::not_checked);
        assert(context.relation_saturation_status() ==
               silex::ProofState::not_checked);
        assert(context.relation_saturation_record_count() == 0);
        assert(context.certification_status() ==
               silex::CertificationMode::unknown);

        assert(CertificationAccess::try_prove_class_order_saturation_with_units(
                context, units, sflint::FmpzConstRef(aux_bound)));
        assert(context.unit_proof_status() == silex::ProofState::verified);
        assert(context.regulator_proof_status() ==
               silex::ProofState::verified);
        assert(context.factor_base_generation_checked_status() ==
               silex::ProofState::verified);
        assert(context.relation_saturation_status() ==
               silex::ProofState::verified);
        // Only ell = 3 | h_cand; no prime below an index bound.
        assert(context.relation_saturation_record_count() == 1);
        assert(set_fmpz_si(ell, 2));
        assert(!CertificationAccess::relation_saturation_proof_record(
                context, sflint::FmpzConstRef(ell), proof_status, rank,
                target_rank, local_primes));
        assert(context.certification_status() ==
               silex::CertificationMode::proven);
        assert(context.analytic_class_regulator_status() ==
               silex::ProofState::not_checked);
    }

    // The index-bound path, given the same prerequisites, also proves the
    // primes up to its bound.
    {
        silex::ClassGroupContext context;
        prepare_minus_23_candidate(context, maximal, 1, 3);
        assert(context.try_certify_with_units(
                units, silex::CertificationMode::unknown, 128));
        assert(context.unit_proof_status() == silex::ProofState::verified);
        assert(CertificationAccess::
                       try_prove_relation_saturation_index_bound_with_units(
                               context, units,
                               sflint::FmpzConstRef(index_bound),
                               sflint::FmpzConstRef(aux_bound)));
        assert(context.relation_saturation_status() ==
               silex::ProofState::verified);
        assert(context.relation_saturation_record_count() == 2);
        assert(set_fmpz_si(ell, 2));
        assert(CertificationAccess::relation_saturation_proof_record(
                context, sflint::FmpzConstRef(ell), proof_status, rank,
                target_rank, local_primes));
        assert(proof_status == silex::ProofState::verified);
        assert(context.certification_status() ==
               silex::CertificationMode::proven);
    }

    // A failed class-order attempt (h_cand = 9 is unsaturated at 3) rolls
    // back the generation check, the unit and regulator states, and the
    // records it wrote.
    {
        silex::ClassGroupContext context;
        prepare_minus_23_candidate(context, maximal, 3, 9, false);
        assert(!CertificationAccess::try_prove_class_order_saturation_with_units(
                context, units, sflint::FmpzConstRef(aux_bound)));
        assert(context.unit_proof_status() == silex::ProofState::not_checked);
        assert(context.regulator_proof_status() ==
               silex::ProofState::not_checked);
        assert(context.factor_base_generation_checked_status() ==
               silex::ProofState::not_checked);
        assert(context.relation_saturation_status() ==
               silex::ProofState::not_checked);
        assert(context.relation_saturation_record_count() == 0);
        assert(set_fmpz_si(ell, 3));
        assert(!CertificationAccess::relation_saturation_proof_record(
                context, sflint::FmpzConstRef(ell), proof_status, rank,
                target_rank, local_primes));
        assert(context.certification_status() ==
               silex::CertificationMode::unknown);
    }

    // An ell already verified by the exact class number (an exact-order
    // proof record with local_primes = 0) is kept by the class-order path
    // and proved again by the ell-local proof on the index-bound path.
    sflint::Fmpz discriminant;
    sflint::Fmpz exact_order;
    assert(set_fmpz_si(discriminant, -23));
    assert(set_fmpz_si(exact_order, 3));
    assert(set_fmpz_si(ell, 3));
    for (const bool index_bound_path : {false, true}) {
        silex::ClassGroupContext context;
        prepare_minus_23_candidate(context, maximal, 1, 3);
        assert(CertificationAccess::
                       try_certify_imaginary_quadratic_from_exact_order(
                               context, silex::CertificationMode::proven,
                               sflint::FmpzConstRef(discriminant),
                               sflint::FmpzConstRef(exact_order)));
        assert(CertificationAccess::relation_saturation_proof_record(
                context, sflint::FmpzConstRef(ell), proof_status, rank,
                target_rank, local_primes));
        assert(proof_status == silex::ProofState::verified);
        assert(local_primes == 0);

        if (index_bound_path) {
            assert(CertificationAccess::
                           try_prove_relation_saturation_index_bound_with_units(
                                   context, units,
                                   sflint::FmpzConstRef(index_bound),
                                   sflint::FmpzConstRef(aux_bound)));
        } else {
            assert(CertificationAccess::
                           try_prove_class_order_saturation_with_units(
                                   context, units,
                                   sflint::FmpzConstRef(aux_bound)));
        }
        assert(CertificationAccess::relation_saturation_proof_record(
                context, sflint::FmpzConstRef(ell), proof_status, rank,
                target_rank, local_primes));
        assert(proof_status == silex::ProofState::verified);
        assert(index_bound_path ? local_primes > 0 : local_primes == 0);
        assert(context.relation_saturation_record_count() ==
               (index_bound_path ? 2 : 1));
        assert(context.relation_saturation_status() ==
               silex::ProofState::verified);
        assert(context.certification_status() ==
               silex::CertificationMode::proven);
    }

    return 0;
}

// try_certify_class_unit_with_zeta keeps complete ell-local saturation
// records.  On Q(sqrt(-23)), h_cand = 3, a saturation proof at ell = 3
// covers every prime dividing h_cand; the later unconditional L(1, chi)
// index-one check then certifies `proven` and leaves those verified records
// and the `verified` status in place.
int test_class_unit_zeta_keeps_complete_saturation_records() {
    silex::NumberField field = quadratic_field(-23);
    silex::Order equation = silex::test::equation_order(field);
    silex::Order maximal(field);
    assert(maximal.maximal_order(equation));

    silex::OrderUnitGroup units;
    assert(units.compute(maximal));
    assert(units.certification_status() == silex::CertificationMode::proven);

    silex::ClassGroupContext context;
    prepare_minus_23_candidate(context, maximal, 1, 3);
    assert(context.try_certify_with_units(
            units, silex::CertificationMode::unknown, 128));

    sflint::Fmpz aux_bound;
    sflint::Fmpz ell;
    assert(set_fmpz_si(aux_bound, 200));
    assert(set_fmpz_si(ell, 3));
    assert(context.try_prove_relation_saturation_with_units(
            units, sflint::FmpzConstRef(ell),
            sflint::FmpzConstRef(aux_bound)));
    assert(context.relation_saturation_status() ==
           silex::ProofState::verified);
    assert(context.relation_saturation_record_count() == 1);
    assert(context.certification_status() ==
           silex::CertificationMode::unknown);

    assert(context.try_certify_class_unit_with_zeta(units, 128));
    assert(context.certification_status() ==
           silex::CertificationMode::proven);
    assert(context.analytic_class_regulator_certification() ==
           silex::CertificationMode::proven);
    assert(context.relation_saturation_status() ==
           silex::ProofState::verified);
    assert(context.relation_saturation_record_count() == 1);
    sflint::Fmpz record_ell;
    silex::ProofState record_status = silex::ProofState::not_checked;
    assert(context.relation_saturation_record(sflint::FmpzRef(record_ell),
                                              record_status, 0));
    assert(sflint::fmpz_equal_si(record_ell, 3));
    assert(record_status == silex::ProofState::verified);
    return 0;
}

// The unconditional analytic index-one route of a `proven`
// try_certify_with_units keeps complete ell-local saturation records.  On
// Q(sqrt(-23)), h_cand = 3, generation is checked below the required bound,
// which is enough for a saturation proof at ell = 3 but not for the early
// promotion, so try_certify_with_units falls through to the L(1, chi)
// index-one check.  That check raises the generation bound, certifies
// `proven`, and leaves the verified ell = 3 record in place.
int test_try_certify_with_units_analytic_keeps_complete_saturation_records() {
    silex::NumberField field = quadratic_field(-23);
    silex::Order equation = silex::test::equation_order(field);
    silex::Order maximal(field);
    assert(maximal.maximal_order(equation));

    silex::OrderUnitGroup units;
    assert(units.compute(maximal));
    assert(units.certification_status() == silex::CertificationMode::proven);

    silex::ClassGroupContext context;
    prepare_minus_23_candidate(context, maximal, 1, 3, false);
    sflint::Fmpz required_bound;
    assert(context.factor_base_generation_bound(
            sflint::FmpzRef(required_bound)));
    assert(sflint::fmpz_cmp_ui(sflint::FmpzConstRef(required_bound), 1) > 0);
    sflint::Fmpz low_bound;
    sflint::fmpz_sub_ui(sflint::FmpzRef(low_bound),
                        sflint::FmpzConstRef(required_bound), 1);
    assert(context.check_factor_base_generation_bound(
            sflint::FmpzConstRef(low_bound)));
    assert(context.try_certify_with_units(
            units, silex::CertificationMode::unknown, 128));

    sflint::Fmpz aux_bound;
    sflint::Fmpz ell;
    assert(set_fmpz_si(aux_bound, 200));
    assert(set_fmpz_si(ell, 3));
    assert(context.try_prove_relation_saturation_with_units(
            units, sflint::FmpzConstRef(ell),
            sflint::FmpzConstRef(aux_bound)));
    assert(context.relation_saturation_status() ==
           silex::ProofState::verified);
    assert(context.relation_saturation_record_count() == 1);
    assert(context.certification_status() ==
           silex::CertificationMode::unknown);

    assert(context.try_certify_with_units(
            units, silex::CertificationMode::proven, 128));
    assert(context.certification_status() ==
           silex::CertificationMode::proven);
    assert(context.analytic_class_regulator_certification() ==
           silex::CertificationMode::proven);
    sflint::Fmpz checked_bound;
    assert(context.factor_base_generation_checked_bound(
            sflint::FmpzRef(checked_bound)));
    assert(sflint::fmpz_cmp(sflint::FmpzConstRef(checked_bound),
                            sflint::FmpzConstRef(required_bound)) >= 0);
    assert(context.relation_saturation_status() ==
           silex::ProofState::verified);
    assert(context.relation_saturation_record_count() == 1);
    sflint::Fmpz record_ell;
    silex::ProofState record_status = silex::ProofState::not_checked;
    assert(context.relation_saturation_record(sflint::FmpzRef(record_ell),
                                              record_status, 0));
    assert(sflint::fmpz_equal_si(record_ell, 3));
    assert(record_status == silex::ProofState::verified);
    return 0;
}

int test_relation_saturation_index_bound_checks_nondivisor_primes() {
    silex::NumberField field = quadratic_field(-47);
    silex::Order equation = silex::test::equation_order(field);
    silex::Order maximal(field);
    assert(maximal.maximal_order(equation));

    silex::ClassGroupCandidateOptions options;
    options.max_candidates = 512;
    options.max_relations = 64;
    sflint::Fmpz factor_base_bound;
    assert(class_group_bound_at_least_two(factor_base_bound, maximal));

    silex::ClassGroupContext context;
    assert(context.compute_candidate(
            maximal, sflint::FmpzConstRef(factor_base_bound), options));
    sflint::Fmpz order_out;
    assert(context.order(sflint::FmpzRef(order_out)));
    assert(sflint::fmpz_equal_si(order_out, 5));

    silex::OrderUnitGroup units;
    assert(units.compute(maximal));
    assert(context.try_certify_with_units(
            units, silex::CertificationMode::proven, 192));

    sflint::Fmpz ell_five;
    sflint::Fmpz index_bound;
    sflint::Fmpz aux_bound;
    assert(set_fmpz_si(ell_five, 5));
    assert(set_fmpz_si(index_bound, 5));
    assert(set_fmpz_si(aux_bound, 101));
    // The only prime factor of B=5 is individually provable.
    assert(context.try_prove_relation_saturation_with_units(
            units, sflint::FmpzConstRef(ell_five),
            sflint::FmpzConstRef(aux_bound)));
    // A bound I <= 5 also requires the primes 2 and 3 that do not divide
    // h_cand = 5.  ell = 2 divides w = 2 and is proved through the torsion;
    // ell = 3 divides neither h_cand nor w and the unit rank is 0, so its
    // target rank is 0 and it records a verified proof with rank 0 and
    // target 0.
    assert(CertificationAccess::
                   try_prove_relation_saturation_index_bound_with_units(
                           context, units, sflint::FmpzConstRef(index_bound),
                           sflint::FmpzConstRef(aux_bound)));
    assert(context.relation_saturation_status() ==
           silex::ProofState::verified);
    assert(context.relation_saturation_record_count() == 3);
    assert(context.certification_status() ==
           silex::CertificationMode::proven);
    sflint::Fmpz ell_three;
    assert(set_fmpz_si(ell_three, 3));
    silex::ProofState proof_status = silex::ProofState::not_checked;
    slong rank = -1;
    slong target_rank = -1;
    slong local_primes = -1;
    assert(CertificationAccess::relation_saturation_proof_record(
            context, sflint::FmpzConstRef(ell_three), proof_status, rank,
            target_rank, local_primes));
    assert(proof_status == silex::ProofState::verified);
    assert(rank == 0);
    assert(target_rank == 0);
    assert(local_primes == 0);

    return 0;
}

int test_analytic_class_unit_proof_requires_factor_base_generation() {
    silex::NumberField field = quadratic_field(210);
    silex::Order equation = silex::test::equation_order(field);
    silex::Order maximal(field);
    assert(maximal.maximal_order(equation));
    assert(maximal.is_maximal());

    silex::ClassGroupCandidateOptions options;
    options.max_candidates = 10000;
    options.max_relations = 1000;

    sflint::Fmpz factor_base_bound;
    assert(set_fmpz_si(factor_base_bound, 10));
    silex::ClassGroupContext context;
    assert(context.compute_candidate(
            maximal, sflint::FmpzConstRef(factor_base_bound), options));
    assert(context.has_presentation());
    assert(context.factor_base_generation_status() ==
           silex::ProofState::unavailable);

    silex::OrderUnitGroup units;
    assert(units.compute(maximal));
    assert(units.certification_status() ==
           silex::CertificationMode::proven);

    // Give the combined proof path a synthetic candidate product whose ratio
    // is exactly one.  It still may not publish the tentative class group
    // until the factor base is proved to generate the full class group.
    sflint::Arb analytic_hR;
    assert(units.class_regulator_product(
            sflint::ArbRef(analytic_hR), context, 192));
    // Pass the flag the route itself reports for this maximal quadratic
    // order, not a literal `true` (T-012): the quadratic L(1, chi) route can
    // fall back to Belabas-Friedman, so whether a held value is unconditional
    // depends on the route that produced it
    // (the `unconditional` output of
    // zeta_class_regulator_product_with_diagnostics, declared in
    // src/zeta/zeta_internal.hpp).
    sflint::Arb reported_hR;
    bool hr_unconditional = false;
    assert(silex::detail::zeta_class_regulator_product_with_diagnostics(
            sflint::ArbRef(reported_hR), maximal, 192, nullptr, nullptr,
            nullptr, &hr_unconditional));
    assert(!CertificationAccess::try_certify_class_unit_with_units(
            context, units, sflint::ArbConstRef(analytic_hR), 192,
            hr_unconditional));
    assert(context.certification_status() ==
           silex::CertificationMode::unknown);
    assert(context.analytic_class_regulator_status() ==
           silex::ProofState::not_checked);
    assert(context.unit_proof_status() == silex::ProofState::not_checked);
    assert(context.regulator_proof_status() ==
           silex::ProofState::not_checked);

    return 0;
}

int test_relation_saturation_analytic_index_bound_with_units_degree_one() {
    silex::NumberField field = degree_one_field();
    silex::Order order;
    order = silex::test::equation_order(field);

    auto prepare_context = [&](silex::ClassGroupContext& context) noexcept {
        sflint::Fmpz bound;
        assert(set_fmpz_si(bound, 2));
        context = silex::ClassGroupContext(order);
        assert(context.is_defined());
        assert(context.build_factor_base(sflint::FmpzConstRef(bound)));

        const silex::FactorBase* base = context.factor_base();
        assert(base != nullptr);
        silex::Relation relation(*base);
        silex::Element alpha(field);
        assert(alpha.set_si(-2));
        assert(relation.set_generator(alpha));
        assert(context.append_relation(relation));
        assert(context.publish_presentation());
        assert(context.has_presentation());
        assert(context.invariant_count() == 0);
    };

    silex::OrderUnitGroup units;
    assert(units.compute(order));

    // The flag the degree-one route itself reports (T-012: use the reported
    // route, not a literal `true`); degree one has no zeta computation and
    // is always unconditional (src/zeta/zeta.cpp:2401-2402).
    sflint::Arb reported_hR;
    bool hr_unconditional = false;
    assert(silex::detail::zeta_class_regulator_product_with_diagnostics(
            sflint::ArbRef(reported_hR), order, 128, nullptr, nullptr,
            nullptr, &hr_unconditional));
    assert(hr_unconditional);

    sflint::Fmpq half;
    sflint::fmpq_set_si(half, 1, 2);
    sflint::Arb analytic_hR;
    sflint::arb_set_fmpq(analytic_hR, half, 128);

    sflint::Fmpz aux_bound;
    assert(set_fmpz_si(aux_bound, 31));

    silex::ClassGroupContext invalid_analytic_context;
    prepare_context(invalid_analytic_context);
    sflint::Arb zero;
    sflint::arb_zero(zero);
    assert(!CertificationAccess::try_analytic_index_bound_with_units(
            invalid_analytic_context, units, sflint::ArbConstRef(zero),
            sflint::FmpzConstRef(aux_bound), 128, hr_unconditional));
    assert(invalid_analytic_context.unit_proof_status() ==
           silex::ProofState::not_checked);
    assert(invalid_analytic_context.regulator_proof_status() ==
           silex::ProofState::not_checked);
    assert(invalid_analytic_context.relation_saturation_status() ==
           silex::ProofState::not_checked);

    silex::ClassGroupContext unavailable_context;
    prepare_context(unavailable_context);
    sflint::Fmpz required_bound;
    assert(unavailable_context.factor_base_generation_bound(
            sflint::FmpzRef(required_bound)));
    assert(unavailable_context.check_factor_base_generation_bound(
            sflint::FmpzConstRef(required_bound)));
    assert(set_fmpz_si(aux_bound, 2));
    assert(!CertificationAccess::try_analytic_index_bound_with_units(
            unavailable_context, units, sflint::ArbConstRef(analytic_hR),
            sflint::FmpzConstRef(aux_bound), 128, hr_unconditional));
    assert(unavailable_context.unit_proof_status() ==
           silex::ProofState::not_checked);
    assert(unavailable_context.regulator_proof_status() ==
           silex::ProofState::not_checked);
    assert(unavailable_context.relation_saturation_status() ==
           silex::ProofState::not_checked);
    assert(unavailable_context.relation_saturation_record_count() == 0);
    assert(unavailable_context.certification_status() ==
           silex::CertificationMode::unknown);

    silex::ClassGroupContext index_one_context;
    prepare_context(index_one_context);
    assert(index_one_context.factor_base_generation_bound(
            sflint::FmpzRef(required_bound)));
    assert(index_one_context.check_factor_base_generation_bound(
            sflint::FmpzConstRef(required_bound)));
    sflint::Arb exact_hR;
    sflint::arb_one(exact_hR);
    assert(CertificationAccess::try_analytic_index_bound_with_units(
            index_one_context, units, sflint::ArbConstRef(exact_hR),
            sflint::FmpzConstRef(aux_bound), 128, hr_unconditional));
    assert(index_one_context.unit_proof_status() ==
           silex::ProofState::verified);
    assert(index_one_context.regulator_proof_status() ==
           silex::ProofState::verified);
    assert(index_one_context.relation_saturation_status() ==
           silex::ProofState::verified);
    assert(index_one_context.relation_saturation_record_count() == 0);
    assert(index_one_context.certification_status() ==
           silex::CertificationMode::proven);

    silex::ClassGroupContext nontrivial_bound_context;
    prepare_context(nontrivial_bound_context);
    assert(nontrivial_bound_context.factor_base_generation_bound(
            sflint::FmpzRef(required_bound)));
    assert(nontrivial_bound_context.check_factor_base_generation_bound(
            sflint::FmpzConstRef(required_bound)));
    assert(set_fmpz_si(aux_bound, 31));
    assert(!CertificationAccess::try_analytic_index_bound_with_units(
            nontrivial_bound_context, units, sflint::ArbConstRef(analytic_hR),
            sflint::FmpzConstRef(aux_bound), 128, hr_unconditional));
    assert(nontrivial_bound_context.unit_proof_status() ==
           silex::ProofState::not_checked);
    assert(nontrivial_bound_context.regulator_proof_status() ==
           silex::ProofState::not_checked);
    assert(nontrivial_bound_context.relation_saturation_status() ==
           silex::ProofState::not_checked);
    assert(nontrivial_bound_context.relation_saturation_record_count() == 0);
    assert(nontrivial_bound_context.certification_status() ==
           silex::CertificationMode::unknown);

    return 0;
}

// In degree one hR = 1 exactly, so both Belabas-Friedman entry points prove
// the class/unit pair by the unconditional analytic index-one argument and
// report relation saturation as `verified` with no per-prime records, as
// try_certify_class_unit_with_zeta does on the same order.
int test_zeta_bf_degree_one_verifies_relation_saturation() {
    silex::NumberField field = degree_one_field();
    silex::Order order;
    order = silex::test::equation_order(field);
    assert(order.degree() == 1);

    auto prepare_context = [&](silex::ClassGroupContext& context) noexcept {
        sflint::Fmpz bound;
        assert(set_fmpz_si(bound, 2));
        context = silex::ClassGroupContext(order);
        assert(context.build_factor_base(sflint::FmpzConstRef(bound)));
        const silex::FactorBase* base = context.factor_base();
        assert(base != nullptr);
        silex::Relation relation(*base);
        silex::Element alpha(field);
        assert(alpha.set_si(-2));
        assert(relation.set_generator(alpha));
        assert(context.append_relation(relation));
        assert(context.publish_presentation());
        sflint::Fmpz required_bound;
        assert(context.factor_base_generation_bound(
                sflint::FmpzRef(required_bound)));
        assert(context.check_factor_base_generation_bound(
                sflint::FmpzConstRef(required_bound)));
        assert(context.relation_saturation_status() ==
               silex::ProofState::not_checked);
    };
    auto assert_proven_and_saturated =
            [](const silex::ClassGroupContext& context,
               const silex::OrderUnitGroup& units) noexcept {
                assert(context.certification_status() ==
                       silex::CertificationMode::proven);
                assert(context.analytic_class_regulator_certification() ==
                       silex::CertificationMode::proven);
                assert(context.relation_saturation_status() ==
                       silex::ProofState::verified);
                assert(context.relation_saturation_record_count() == 0);
                assert(units.certification_status() ==
                       silex::CertificationMode::proven);
            };

    silex::OrderUnitGroup units;
    assert(units.compute(order));

    silex::ClassGroupContext zeta_context;
    prepare_context(zeta_context);
    assert(zeta_context.try_certify_class_unit_with_zeta(units, 64));
    assert_proven_and_saturated(zeta_context, units);

    silex::ClassGroupContext bf_context;
    prepare_context(bf_context);
    assert(bf_context.try_certify_class_unit_with_zeta_bf(units, 20000, 64));
    assert(bf_context.zeta_bf_proof_status() == silex::ProofState::verified);
    assert_proven_and_saturated(bf_context, units);

    sflint::Arb zeta_hR;
    sflint::Arb error_bound;
    ulong cutoff = 0;
    slong work_precision = 0;
    assert(silex::zeta_class_regulator_product_bf_audit(
            sflint::ArbRef(zeta_hR), sflint::ArbRef(error_bound), cutoff,
            work_precision, order, 20000, 64));
    silex::ClassGroupContext audit_context;
    prepare_context(audit_context);
    assert(CertificationAccess::try_certify_class_unit_with_bf_audit(
            audit_context, units, sflint::ArbConstRef(zeta_hR),
            sflint::ArbConstRef(error_bound), cutoff, 20000, 64,
            work_precision));
    assert(audit_context.zeta_bf_proof_status() ==
           silex::ProofState::verified);
    assert_proven_and_saturated(audit_context, units);
    return 0;
}

// The internal fallback try_analytic_index_bound_with_units_ keeps complete
// ell-local saturation records, like the other unconditional analytic
// index-one routes.  On Q(sqrt(-23)), h_cand = 3, a saturation proof at
// ell = 3 covers every prime dividing h_cand; the L(1, chi) index-one check
// then certifies `proven` and leaves the verified ell = 3 record in place.
int test_analytic_index_bound_keeps_complete_saturation_records() {
    silex::NumberField field = quadratic_field(-23);
    silex::Order equation = silex::test::equation_order(field);
    silex::Order maximal(field);
    assert(maximal.maximal_order(equation));

    silex::OrderUnitGroup units;
    assert(units.compute(maximal));
    assert(units.certification_status() == silex::CertificationMode::proven);

    silex::ClassGroupContext context;
    prepare_minus_23_candidate(context, maximal, 1, 3);
    assert(context.try_certify_with_units(
            units, silex::CertificationMode::unknown, 128));

    sflint::Fmpz aux_bound;
    sflint::Fmpz ell;
    assert(set_fmpz_si(aux_bound, 200));
    assert(set_fmpz_si(ell, 3));
    assert(context.try_prove_relation_saturation_with_units(
            units, sflint::FmpzConstRef(ell),
            sflint::FmpzConstRef(aux_bound)));
    assert(context.relation_saturation_status() ==
           silex::ProofState::verified);
    assert(context.relation_saturation_record_count() == 1);

    sflint::Arb analytic_hR;
    bool hr_unconditional = false;
    assert(silex::detail::zeta_class_regulator_product_with_diagnostics(
            sflint::ArbRef(analytic_hR), maximal, 128, nullptr, nullptr,
            nullptr, &hr_unconditional));
    assert(hr_unconditional);
    assert(CertificationAccess::try_analytic_index_bound_with_units(
            context, units, sflint::ArbConstRef(analytic_hR),
            sflint::FmpzConstRef(aux_bound), 128, hr_unconditional));
    assert(context.certification_status() ==
           silex::CertificationMode::proven);
    assert(context.relation_saturation_status() ==
           silex::ProofState::verified);
    assert(context.relation_saturation_record_count() == 1);
    sflint::Fmpz record_ell;
    silex::ProofState record_status = silex::ProofState::not_checked;
    assert(context.relation_saturation_record(sflint::FmpzRef(record_ell),
                                              record_status, 0));
    assert(sflint::fmpz_equal_si(record_ell, 3));
    assert(record_status == silex::ProofState::verified);
    return 0;
}

// A public generation check at a bound below the required generation bound
// does not establish that the factor base generates the class group, so it
// cannot stand in for the full check when a stored unconditional analytic
// record would promote.  check_factor_base_generation_bound(1) records a
// verified check at bound 1 once an earlier check has failed; the `proven`
// label reached afterwards must rest on a check that covers the required
// bound.  Q(sqrt(10)): h = 2.  A `grh` transaction records a
// Belabas-Friedman check, so the unconditional record (the quadratic
// L(1, chi) route) is stored here through the internal access.
int test_low_bound_generation_check_does_not_promote() {
    silex::NumberField field = quadratic_field(10);
    silex::Order equation_order = silex::test::equation_order(field);
    silex::Order maximal_order(field);
    assert(maximal_order.maximal_order(equation_order));
    sflint::Fmpz factor_base_bound;
    assert(silex::factor_base_class_group_bound(
            sflint::FmpzRef(factor_base_bound), maximal_order));

    silex::ClassGroupComputeOptions options;
    options.zeta_bf_max_cutoff = 20000;
    options.requested_certification = silex::CertificationMode::grh;
    silex::ClassGroupContext class_group;
    silex::OrderUnitGroup units;
    assert(units.compute_with_class_group(
            class_group, maximal_order,
            sflint::FmpzConstRef(factor_base_bound), options, 128));
    assert(class_group.certification_status() ==
           silex::CertificationMode::grh);
    assert(class_group.analytic_class_regulator_certification() ==
           silex::CertificationMode::grh);
    CertificationAccess::record_grh_acceptance_analytic_check(class_group,
                                                              true);
    assert(class_group.analytic_class_regulator_certification() ==
           silex::CertificationMode::proven);
    assert(class_group.certification_status() ==
           silex::CertificationMode::grh);

    silex::ClassGroupContext proven_class_group;
    silex::OrderUnitGroup proven_units;
    silex::ClassGroupComputeOptions proven_options = options;
    proven_options.requested_certification =
            silex::CertificationMode::proven;
    assert(proven_units.compute_with_class_group(
            proven_class_group, maximal_order,
            sflint::FmpzConstRef(factor_base_bound), proven_options, 128));
    assert(proven_units.certification_status() ==
           silex::CertificationMode::proven);

    sflint::Fmpz generation_bound;
    assert(class_group.factor_base_generation_bound(
            sflint::FmpzRef(generation_bound)));
    assert(sflint::fmpz_cmp_ui(sflint::FmpzConstRef(generation_bound), 1) >
           0);
    sflint::Fmpz build_bound;
    assert(class_group.factor_base_build_bound(sflint::FmpzRef(build_bound)));

    // A check beyond the build bound fails and clears the verified check;
    // a check at bound 1 then verifies trivially.
    sflint::Fmpz beyond_build;
    sflint::fmpz_add_ui(sflint::FmpzRef(beyond_build),
                        sflint::FmpzConstRef(build_bound), 1);
    assert(!class_group.check_factor_base_generation_bound(
            sflint::FmpzConstRef(beyond_build)));
    sflint::Fmpz one;
    sflint::fmpz_one(sflint::FmpzRef(one));
    assert(class_group.check_factor_base_generation_bound(
            sflint::FmpzConstRef(one)));
    sflint::Fmpz checked_bound;
    assert(class_group.factor_base_generation_checked_bound(
            sflint::FmpzRef(checked_bound)));
    assert(sflint::fmpz_is_one(checked_bound));

    // Precision 1 disables the L(1, chi) recompute (the zeta product is
    // unavailable there), so the stored record is the only analytic route,
    // and with a check at bound 1 it must not promote.  The class group
    // still becomes `proven` through the saturation route, which re-runs
    // the generation check at the required bound and leaves its ell = 2
    // record (h = 2); the stored record route leaves none.
    // try_certify_with_units offers no way to switch the saturation route
    // off, so the stored record route is seen only through these side
    // effects.
    {
        sflint::Arb precision_one_hR;
        assert(!silex::zeta_class_regulator_product(
                sflint::ArbRef(precision_one_hR), maximal_order, 1));
    }
    sflint::Fmpz class_order;
    assert(class_group.order(sflint::FmpzRef(class_order)));
    assert(sflint::fmpz_equal_si(class_order, 2));
    assert(class_group.relation_saturation_record_count() == 0);
    assert(class_group.try_certify_with_units(
            proven_units, silex::CertificationMode::proven, 1));
    assert(class_group.certification_status() ==
           silex::CertificationMode::proven);
    assert(class_group.factor_base_generation_checked_bound(
            sflint::FmpzRef(checked_bound)));
    assert(sflint::fmpz_cmp(sflint::FmpzConstRef(checked_bound),
                            sflint::FmpzConstRef(generation_bound)) >= 0);
    assert(class_group.relation_saturation_record_count() == 1);
    sflint::Fmpz record_ell;
    silex::ProofState record_status = silex::ProofState::not_checked;
    assert(class_group.relation_saturation_record(
            sflint::FmpzRef(record_ell), record_status, 0));
    assert(sflint::fmpz_equal_si(record_ell, 2));
    assert(record_status == silex::ProofState::verified);
    return 0;
}

// A `grh` request takes the Belabas-Friedman residue in degree two as in
// every other degree; a `proven` request keeps the unconditional quadratic
// L(1, chi) route first.  On x^2 - 10007 (D = 40028, maximal order) the
// default route gives the unconditional value, and accept_grh_residue gives
// a Belabas-Friedman value with its audit data that overlaps it.  The cache
// recomputes a value taken that way for a request without the flag, and an
// unconditional value serves both.
int test_grh_request_takes_belabas_friedman_residue() {
    silex::NumberField field = quadratic_field(10007);
    silex::Order equation_order = silex::test::equation_order(field);
    silex::Order maximal_order(field);
    assert(maximal_order.maximal_order(equation_order));

    sflint::Arb unconditional_hR;
    bool unconditional = false;
    assert(silex::detail::zeta_class_regulator_product_with_diagnostics(
            sflint::ArbRef(unconditional_hR), maximal_order, 128, nullptr,
            nullptr, nullptr, &unconditional));
    assert(unconditional);

    sflint::Arb grh_hR;
    silex::detail::ZetaBfRouteAudit audit;
    unconditional = true;
    assert(silex::detail::zeta_class_regulator_product_with_diagnostics(
            sflint::ArbRef(grh_hR), maximal_order, 128, nullptr, nullptr,
            nullptr, &unconditional, &audit, true));
    assert(!unconditional);
    assert(audit.cutoff > 0 && audit.requested_precision == 128);
    assert(::arb_overlaps(grh_hR.raw(), unconditional_hR.raw()) != 0);

    silex::detail::AnalyticClassRegulatorCache cache;
    assert(cache.ensure(maximal_order, 128, nullptr, nullptr, false, true));
    assert(!cache.value_unconditional());
    assert(cache.value_bf_audit() != nullptr);
    // A request without the flag does not reuse the GRH value.
    assert(cache.ensure(maximal_order, 128));
    assert(cache.value_unconditional());
    assert(cache.value_bf_audit() == nullptr);
    // The unconditional value now serves a grh request as well.
    assert(cache.ensure(maximal_order, 128, nullptr, nullptr, false, true));
    assert(cache.value_unconditional());
    return 0;
}

// The unconditional analytic index-one routes that do not keep a complete
// saturation proof clear the ell-local proof records together with the
// per-prime records, so no proof record is left beside the `verified`
// status.  On Q(sqrt(-23)), h_cand = 3, a saturation proof at ell = 2
// (ell | w = 2) leaves a verified ell = 2 record and proof record, which do
// not cover ell = 3 | h_cand; each route then certifies `proven` and clears
// both.
int test_analytic_index_one_routes_clear_saturation_proof_records() {
    silex::NumberField field = quadratic_field(-23);
    silex::Order equation = silex::test::equation_order(field);
    silex::Order maximal(field);
    assert(maximal.maximal_order(equation));

    silex::OrderUnitGroup units;
    assert(units.compute(maximal));
    assert(units.certification_status() == silex::CertificationMode::proven);

    sflint::Fmpz aux_bound;
    sflint::Fmpz two;
    assert(set_fmpz_si(aux_bound, 200));
    assert(set_fmpz_si(two, 2));
    auto has_proof_record = [&](const silex::ClassGroupContext& context)
            noexcept {
        silex::ProofState status = silex::ProofState::not_checked;
        slong rank = -1;
        slong target_rank = -1;
        slong local_primes = -1;
        return CertificationAccess::relation_saturation_proof_record(
                context, sflint::FmpzConstRef(two), status, rank,
                target_rank, local_primes);
    };
    auto prepare_context = [&](silex::ClassGroupContext& context) noexcept {
        prepare_minus_23_candidate(context, maximal, 1, 3);
        assert(context.try_certify_with_units(
                units, silex::CertificationMode::unknown, 128));
        assert(context.try_prove_relation_saturation_with_units(
                units, sflint::FmpzConstRef(two),
                sflint::FmpzConstRef(aux_bound)));
        assert(context.relation_saturation_record_count() == 1);
        assert(context.relation_saturation_status() !=
               silex::ProofState::verified);
        assert(has_proof_record(context));
        assert(context.certification_status() ==
               silex::CertificationMode::unknown);
    };
    auto assert_cleared = [&](const silex::ClassGroupContext& context)
            noexcept {
        assert(context.certification_status() ==
               silex::CertificationMode::proven);
        assert(context.relation_saturation_status() ==
               silex::ProofState::verified);
        assert(context.relation_saturation_record_count() == 0);
        assert(!has_proof_record(context));
    };

    // try_certify_with_units(proven): the L(1, chi) index-one check of
    // try_certify_analytic_class_regulator_.
    {
        silex::ClassGroupContext context;
        prepare_context(context);
        assert(context.try_certify_with_units(
                units, silex::CertificationMode::proven, 128));
        assert_cleared(context);
    }

    // try_certify_with_units(proven): promotion from an unconditional
    // analytic check recorded earlier.
    {
        silex::ClassGroupContext context;
        prepare_context(context);
        CertificationAccess::record_grh_acceptance_analytic_check(context,
                                                                  true);
        assert(context.analytic_class_regulator_certification() ==
               silex::CertificationMode::proven);
        assert(context.certification_status() ==
               silex::CertificationMode::unknown);
        assert(context.try_certify_with_units(
                units, silex::CertificationMode::proven, 128));
        assert_cleared(context);
    }

    // try_certify_class_unit_with_zeta.
    {
        silex::ClassGroupContext context;
        prepare_context(context);
        assert(context.try_certify_class_unit_with_zeta(units, 128));
        assert_cleared(context);
    }

    // The internal fallback try_analytic_index_bound_with_units_.
    {
        silex::ClassGroupContext context;
        prepare_context(context);
        sflint::Arb analytic_hR;
        bool hr_unconditional = false;
        assert(silex::detail::zeta_class_regulator_product_with_diagnostics(
                sflint::ArbRef(analytic_hR), maximal, 128, nullptr, nullptr,
                nullptr, &hr_unconditional));
        assert(hr_unconditional);
        assert(CertificationAccess::try_analytic_index_bound_with_units(
                context, units, sflint::ArbConstRef(analytic_hR),
                sflint::FmpzConstRef(aux_bound), 128, hr_unconditional));
        assert_cleared(context);
    }
    return 0;
}

// The exact imaginary-quadratic route stores a proof at each ell | h only
// where none is verified yet: an ell-local proof already verified at
// ell | h is kept with its own data, and no second record is added.  On
// Q(sqrt(-23)), h = 3, the ell = 3 proof runs the ell-local test (target
// rank one), and try_certify_quadratic then certifies `proven` through the
// exact class number.
int test_exact_route_keeps_verified_ell_local_proof() {
    silex::NumberField field = quadratic_field(-23);
    silex::Order equation = silex::test::equation_order(field);
    silex::Order maximal(field);
    assert(maximal.maximal_order(equation));

    silex::OrderUnitGroup units;
    assert(units.compute(maximal));

    silex::ClassGroupContext context;
    prepare_minus_23_candidate(context, maximal, 1, 3);
    assert(context.try_certify_with_units(
            units, silex::CertificationMode::unknown, 128));

    sflint::Fmpz aux_bound;
    sflint::Fmpz ell;
    assert(set_fmpz_si(aux_bound, 200));
    assert(set_fmpz_si(ell, 3));
    assert(context.try_prove_relation_saturation_with_units(
            units, sflint::FmpzConstRef(ell),
            sflint::FmpzConstRef(aux_bound)));
    assert(context.certification_status() ==
           silex::CertificationMode::unknown);

    silex::ProofState status = silex::ProofState::not_checked;
    slong rank = -1;
    slong target_rank = -1;
    slong local_primes = -1;
    assert(CertificationAccess::relation_saturation_proof_record(
            context, sflint::FmpzConstRef(ell), status, rank, target_rank,
            local_primes));
    assert(status == silex::ProofState::verified);
    assert(target_rank > 0);
    assert(local_primes > 0);

    assert(context.try_certify_quadratic(silex::CertificationMode::proven));
    assert(context.certification_status() ==
           silex::CertificationMode::proven);
    assert(context.relation_saturation_status() ==
           silex::ProofState::verified);
    assert(context.relation_saturation_record_count() == 1);

    silex::ProofState status_after = silex::ProofState::not_checked;
    slong rank_after = -1;
    slong target_rank_after = -1;
    slong local_primes_after = -1;
    assert(CertificationAccess::relation_saturation_proof_record(
            context, sflint::FmpzConstRef(ell), status_after, rank_after,
            target_rank_after, local_primes_after));
    assert(status_after == silex::ProofState::verified);
    assert(rank_after == rank);
    assert(target_rank_after == target_rank);
    assert(local_primes_after == local_primes);
    return 0;
}

// The public bounded saturation pass never weakens the metadata of a
// `proven` context.  On Q(sqrt(-23)) with h_cand = h = 3 no bounded search
// can clear ell = 3, so a pass on a `grh`-or-weaker context rewrites the
// ell-record and the status to `unavailable` (its records describe the
// search); on the `proven` context the pass, and the validation memo replay
// that mirrors it, keep the verified ell-record and status.  On a `proven`
// Q(sqrt(2)) context with h_cand = 1 and no unit proof the pass records
// nothing, so the unit and regulator states stay `not_checked`.
//
// Only successful passes are covered.  The other new promise (a failed pass
// that appended no relation restores every certification field) cannot be
// reached through the public API: every input the pass rejects is rejected
// before it clears any record, and after that point it fails without an
// append only on an internal error (private storage allocation, the row
// module checkpoint, or the torsion order of a set unit group).
int test_bounded_saturation_keeps_proven_metadata() {
    silex::NumberField field = quadratic_field(-23);
    silex::Order equation = silex::test::equation_order(field);
    silex::Order maximal(field);
    assert(maximal.maximal_order(equation));

    silex::OrderUnitGroup units;
    assert(units.compute(maximal));
    assert(units.certification_status() == silex::CertificationMode::proven);

    sflint::Fmpz aux_bound;
    sflint::Fmpz ell;
    sflint::Fmpz class_order;
    assert(set_fmpz_si(aux_bound, 200));
    assert(set_fmpz_si(ell, 3));
    assert(set_fmpz_si(class_order, 3));
    sflint::Fmpz record_ell;
    silex::ProofState record_status = silex::ProofState::not_checked;
    bool changed = true;
    bool saturated = true;

    silex::ClassGroupContext unproven;
    prepare_minus_23_candidate(unproven, maximal, 1, 3);
    assert(unproven.try_certify_with_units(
            units, silex::CertificationMode::unknown, 128));
    assert(unproven.try_prove_relation_saturation_with_units(
            units, sflint::FmpzConstRef(ell),
            sflint::FmpzConstRef(aux_bound)));
    assert(unproven.certification_status() ==
           silex::CertificationMode::unknown);
    assert(unproven.saturate_relations_bounded_with_units(
            changed, saturated, units, sflint::FmpzConstRef(aux_bound), 2, 2));
    assert(!changed);
    assert(!saturated);
    assert(unproven.relation_saturation_status() ==
           silex::ProofState::unavailable);
    assert(unproven.relation_saturation_record_count() == 1);
    assert(unproven.relation_saturation_record(
            sflint::FmpzRef(record_ell), record_status, 0));
    assert(record_status == silex::ProofState::unavailable);

    silex::ClassGroupContext context;
    prepare_minus_23_candidate(context, maximal, 1, 3);
    assert(context.try_certify_with_units(
            units, silex::CertificationMode::unknown, 128));
    assert(context.try_prove_relation_saturation_with_units(
            units, sflint::FmpzConstRef(ell),
            sflint::FmpzConstRef(aux_bound)));
    assert(context.try_certify_quadratic(silex::CertificationMode::proven));
    assert(context.certification_status() ==
           silex::CertificationMode::proven);
    assert(context.relation_saturation_status() ==
           silex::ProofState::verified);

    const auto expect_kept = [&]() {
        assert(context.certification_status() ==
               silex::CertificationMode::proven);
        assert(context.relation_saturation_status() ==
               silex::ProofState::verified);
        assert(context.relation_saturation_record_count() == 1);
        assert(context.relation_saturation_record(
                sflint::FmpzRef(record_ell), record_status, 0));
        assert(sflint::fmpz_equal_si(record_ell, 3));
        assert(record_status == silex::ProofState::verified);
        silex::ProofState proof_status = silex::ProofState::not_checked;
        slong rank = -1;
        slong target_rank = -1;
        slong local_primes = -1;
        assert(CertificationAccess::relation_saturation_proof_record(
                context, sflint::FmpzConstRef(ell), proof_status, rank,
                target_rank, local_primes));
        assert(proof_status == silex::ProofState::verified);
    };

    changed = true;
    saturated = true;
    assert(context.saturate_relations_bounded_with_units(
            changed, saturated, units, sflint::FmpzConstRef(aux_bound), 2, 2));
    assert(!changed);
    assert(!saturated);
    assert(context.relation_count() == 2);
    expect_kept();
    assert(context.unit_proof_status() == silex::ProofState::verified);
    assert(context.regulator_proof_status() == silex::ProofState::verified);

    assert(CertificationAccess::replay_unchanged_bounded_relation_saturation(
            context, units, sflint::FmpzConstRef(class_order)));
    expect_kept();

    silex::NumberField real_field = quadratic_field(2);
    silex::Order real_order = silex::test::equation_order(real_field);
    assert(real_order.is_maximal());
    silex::OrderUnitGroup real_units;
    assert(real_units.compute(real_order));
    assert(real_units.certification_status() ==
           silex::CertificationMode::proven);
    silex::ClassGroupCandidateOptions real_options;
    real_options.max_candidates = 256;
    real_options.max_relations = 32;
    sflint::Fmpz real_bound;
    assert(class_group_bound_at_least_two(real_bound, real_order));
    silex::ClassGroupContext real;
    assert(real.compute_candidate(real_order,
                                  sflint::FmpzConstRef(real_bound),
                                  real_options));
    assert(real.check_factor_base_generation_bound(
            sflint::FmpzConstRef(real_bound)));
    assert(real.try_certify_quadratic(silex::CertificationMode::proven));
    assert(real.certification_status() == silex::CertificationMode::proven);
    assert(real.unit_proof_status() == silex::ProofState::not_checked);
    changed = true;
    saturated = false;
    assert(real.saturate_relations_bounded_with_units(
            changed, saturated, real_units, sflint::FmpzConstRef(aux_bound),
            2, 2));
    assert(!changed);
    assert(saturated);
    assert(real.certification_status() == silex::CertificationMode::proven);
    assert(real.relation_saturation_status() == silex::ProofState::verified);
    assert(real.relation_saturation_record_count() == 0);
    assert(real.unit_proof_status() == silex::ProofState::not_checked);
    assert(real.regulator_proof_status() == silex::ProofState::not_checked);
    return 0;
}

int test_compute_candidate_preserves_on_failure() {
    silex::NumberField field = degree_one_field();
    silex::Order order;
    order = silex::test::equation_order(field);

    silex::ClassGroupContext context(order);
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 2));
    assert(context.build_factor_base(sflint::FmpzConstRef(bound)));

    const silex::FactorBase* base = context.factor_base();
    assert(base != nullptr);
    silex::Relation relation(*base);
    silex::Element alpha(field);
    assert(alpha.set_si(4));
    assert(relation.set_generator(alpha));
    assert(context.append_relation(relation));
    assert(context.publish_presentation());

    sflint::Fmpz order_before;
    assert(context.order(sflint::FmpzRef(order_before)));
    assert(sflint::fmpz_equal_si(order_before, 2));

    silex::ClassGroupCandidateOptions bad_options;
    bad_options.max_candidates = 0;
    assert(!context.compute_candidate(order, sflint::FmpzConstRef(bound),
                                      bad_options));
    assert(context.has_presentation());
    assert(context.generator_count() == 1);
    assert(context.relation_count() == 1);

    sflint::Fmpz order_after;
    assert(context.order(sflint::FmpzRef(order_after)));
    assert(sflint::fmpz_equal_si(order_after, 2));

    bad_options.max_candidates = -1;
    assert(!context.compute_candidate(order, sflint::FmpzConstRef(bound),
                                      bad_options));
    assert(context.order(sflint::FmpzRef(order_after)));
    assert(sflint::fmpz_equal_si(order_after, 2));

    bad_options.max_candidates = WORD_MAX;
    bad_options.max_relations = 0;
    assert(!context.compute_candidate(order, sflint::FmpzConstRef(bound),
                                      bad_options));
    assert(context.order(sflint::FmpzRef(order_after)));
    assert(sflint::fmpz_equal_si(order_after, 2));

    bad_options.max_relations = -1;
    assert(!context.compute_candidate(order, sflint::FmpzConstRef(bound),
                                      bad_options));
    assert(context.order(sflint::FmpzRef(order_after)));
    assert(sflint::fmpz_equal_si(order_after, 2));

    return 0;
}

int test_move_and_swap() {
    silex::NumberField field = degree_one_field();
    silex::Order order;
    order = silex::test::equation_order(field);

    silex::ClassGroupContext left(order);
    silex::ClassGroupContext right(order);
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 2));
    assert(left.build_factor_base(sflint::FmpzConstRef(bound)));

    const silex::FactorBase* base = left.factor_base();
    assert(base != nullptr);
    silex::Relation relation(*base);
    silex::Element alpha(field);
    assert(alpha.set_si(4));
    assert(relation.set_generator(alpha));
    assert(left.append_relation(relation));
    assert(left.publish_presentation());
    assert(!right.has_factor_base());

    swap(left, right);
    assert(!left.has_factor_base());
    assert(right.has_presentation());

    silex::ClassGroupContext moved(std::move(right));
    assert(moved.has_presentation());
    assert(!right.has_presentation());

    sflint::Fmpz order_out;
    assert(moved.order(sflint::FmpzRef(order_out)));
    assert(sflint::fmpz_equal_si(order_out, 2));

    const silex::FactorBase* moved_base = moved.factor_base();
    assert(moved_base != nullptr);

    sflint::FmpzMat generator_rows(1, 1);
    assert(moved.invariant_generator_matrix(
            sflint::FmpzMatRef(generator_rows)));

    silex::FractionalIdeal class_generator(order);
    sflint::FmpzMat factor_row(1, 1);
    sflint::FmpzMat coords(1, 1);
    assert(moved.invariant_generator(class_generator, 0));
    assert(silex::ideal_factor_over_base(sflint::FmpzMatRef(factor_row),
                                         class_generator, *moved_base));
    assert(sflint::fmpz_equal(
            sflint::fmpz_mat_entry(sflint::FmpzMatConstRef(factor_row), 0, 0),
            sflint::fmpz_mat_entry(
                    sflint::FmpzMatConstRef(generator_rows), 0, 0)));
    assert(moved.ideal_class_coordinates(sflint::FmpzMatRef(coords),
                                         class_generator));
    assert(mat_entry_is_si(coords, 0, 0, 1));

    silex::FactoredElement power_witness(field);
    silex::Element witness_value(field);
    silex::FractionalIdeal witness_ideal(order);
    silex::FractionalIdeal expected_power(order);
    assert(moved.invariant_generator_power_witness(power_witness, 0));
    assert(power_witness.evaluate(witness_value));
    assert(witness_ideal.set_principal(witness_value));
    assert(expected_power.pow_fmpz(class_generator,
                                  sflint::FmpzConstRef(order_out)));
    assert(witness_ideal.equal(expected_power));

    assert(right.define(order));
    assert(right.is_defined());
    assert(!right.has_factor_base());

    silex::ClassGroupContext assigned;
    assigned = std::move(moved);
    assert(assigned.has_presentation());
    assert(!moved.has_presentation());
    assert(moved.define(order));
    assert(moved.is_defined());
    assert(!moved.has_factor_base());

    assigned.clear();
    assert(!assigned.is_defined());
    assert(assigned.define(order));
    assert(assigned.is_defined());
    assert(!assigned.has_factor_base());

    return 0;
}

}  // namespace

int test_grh_provenance_records() {
    // GRH provenance of a grh class/unit result, and the plumbing of the
    // GRH generation record.  x^3 + x + 200 (|D| = 1080004): the grh
    // policy's GRH generation bound is the BDF bound 19 (the smallest
    // integer cutoff where the criterion holds), and the Minkowski-type bound
    // is 295, so generation rests on GRH; completeness rests on a
    // Belabas-Friedman hR.  The result is published on the small-field base,
    // built to 19 itself: the proven requirement 263 is above the
    // minimum-size bound 76 (19 doubled until the base has more than 20
    // prime ideals), so it does not floor that base, and nthideal(3) is
    // at most 19.
    silex::NumberField field = cubic_field(1, 200);
    silex::Order equation_order = silex::test::equation_order(field);
    silex::Order maximal_order(field);
    assert(maximal_order.maximal_order(equation_order));
    sflint::Fmpz minkowski;
    assert(silex::factor_base_class_group_bound(sflint::FmpzRef(minkowski),
                                               maximal_order));

    silex::ClassGroupComputeOptions options;
    options.max_candidates = 5000;
    options.max_relations = 500;
    options.zeta_bf_max_cutoff = 20000;
    options.requested_certification = silex::CertificationMode::grh;
    silex::ClassGroupContext context;
    silex::OrderUnitGroup units;
    assert(units.compute_with_class_group(
            context, maximal_order, sflint::FmpzConstRef(minkowski), options,
            128));
    assert(context.certification_status() == silex::CertificationMode::grh);
    assert(context.factor_base_generation_status() !=
           silex::ProofState::verified);

    sflint::Fmpz value;
    assert(context.factor_base_generation_certification() ==
           silex::CertificationMode::grh);
    assert(context.factor_base_generation_basis() ==
           silex::ClassGroupGenerationBasis::bdf);
    assert(context.factor_base_generation_certification_bound(
            sflint::FmpzRef(value)));
    assert(sflint::fmpz_equal_si(value, 19));
    assert(context.class_unit_completeness_certification() ==
           silex::CertificationMode::grh);
    assert(context.class_unit_completeness_basis() ==
           silex::ClassUnitCompletenessBasis::belabas_friedman);

    // Base completeness, checked against prime decomposition directly:
    // every prime ideal of norm at most the build bound 19 is in the base,
    // including both primes of a split pair, inert primes and ramified
    // primes.  Under GRH these primes generate the class group because 19
    // is at least the GRH generation bound 19.
    const slong grh_build_bound = 19;
    assert(context.factor_base_build_bound(sflint::FmpzRef(value)));
    assert(sflint::fmpz_equal_si(value, grh_build_bound));
    const silex::FactorBase* grh_base = context.factor_base();
    assert(grh_base != nullptr);
    slong checked_primes = 0;
    slong checked_higher_degree = 0;
    slong checked_ramified = 0;
    for (ulong p = 2; p <= static_cast<ulong>(grh_build_bound);
         p = n_nextprime(p, 1)) {
        sflint::Fmpz rational_prime;
        sflint::fmpz_set_ui(sflint::FmpzRef(rational_prime), p);
        silex::PrimeIdealList above;
        assert(silex::decompose_prime(above, maximal_order,
                                      sflint::FmpzConstRef(rational_prime)));
        assert(above.size() > 0);
        for (slong i = 0; i < above.size(); ++i) {
            const silex::PrimeIdeal* prime = above.at(i);
            assert(prime != nullptr);
            sflint::Fmpz norm;
            assert(prime->norm(sflint::FmpzRef(norm)));
            if (sflint::fmpz_cmp_ui(sflint::FmpzConstRef(norm),
                                    static_cast<ulong>(grh_build_bound)) >
                0) {
                continue;
            }
            assert(grh_base->contains(*prime));
            ++checked_primes;
            checked_higher_degree += prime->residue_degree() > 1 ? 1 : 0;
            checked_ramified += prime->ramification_index() > 1 ? 1 : 0;
        }
    }
    assert(checked_primes == grh_base->length());
    assert(checked_higher_degree > 0);
    assert(checked_ramified > 0);

    // Only the two GRH theorems are recordable, and the GRH bound must not
    // exceed the build bound (19 here).
    sflint::Fmpz grh_bound;
    assert(set_fmpz_si(grh_bound, 20));
    assert(!CertificationAccess::record_grh_factor_base_generation(
            context, sflint::FmpzConstRef(grh_bound),
            silex::ClassGroupGenerationBasis::bach));
    assert(set_fmpz_si(grh_bound, 15));
    assert(!CertificationAccess::record_grh_factor_base_generation(
            context, sflint::FmpzConstRef(grh_bound),
            silex::ClassGroupGenerationBasis::minkowski_type));
    assert(!CertificationAccess::record_grh_factor_base_generation(
            context, sflint::FmpzConstRef(grh_bound),
            silex::ClassGroupGenerationBasis::none));
    assert(context.factor_base_generation_basis() ==
           silex::ClassGroupGenerationBasis::bdf);
    // A Bach record (the theorem chosen when Bach's bound is the smaller)
    // is reported as such, with its bound.
    assert(CertificationAccess::record_grh_factor_base_generation(
            context, sflint::FmpzConstRef(grh_bound),
            silex::ClassGroupGenerationBasis::bach));
    assert(context.factor_base_generation_certification() ==
           silex::CertificationMode::grh);
    assert(context.factor_base_generation_basis() ==
           silex::ClassGroupGenerationBasis::bach);
    assert(context.factor_base_generation_certification_bound(
            sflint::FmpzRef(value)));
    assert(sflint::fmpz_equal_si(value, 15));
    assert(context.factor_base_generation_status() !=
           silex::ProofState::verified);

    // The proven partner: unconditional generation and completeness.
    // Generation rests on Zimmert's twin-class bound
    // ceil(sqrt(1080004) / 3.9519...) = 263 (Korollar 1, certified enclosure
    // of F), below the Minkowski-type bound 295, with no hypothesis on the class of
    // the different (GB-kor1-generation).
    options.requested_certification = silex::CertificationMode::proven;
    silex::ClassGroupContext proven;
    silex::OrderUnitGroup proven_units;
    assert(proven_units.compute_with_class_group(
            proven, maximal_order, sflint::FmpzConstRef(minkowski), options,
            128));
    assert(proven.certification_status() ==
           silex::CertificationMode::proven);
    assert(proven.factor_base_generation_certification() ==
           silex::CertificationMode::proven);
    assert(proven.factor_base_generation_basis() ==
           silex::ClassGroupGenerationBasis::zimmert_twin_class);
    assert(CertificationAccess::factor_base_generation_different_route(
                   proven) ==
           silex::detail::GenerationDifferentRoute::kor1_generation);
    assert(sflint::fmpz_equal_si(minkowski, 295));
    assert(proven.factor_base_generation_certification_bound(
            sflint::FmpzRef(value)));
    assert(sflint::fmpz_equal_si(value, 263));
    assert(proven.class_unit_completeness_certification() ==
           silex::CertificationMode::proven);
    assert(proven.class_unit_completeness_basis() ==
           silex::ClassUnitCompletenessBasis::unconditional_certification);

    // A context without a presentation reports nothing.
    silex::ClassGroupContext empty;
    assert(empty.factor_base_generation_certification() ==
           silex::CertificationMode::unknown);
    assert(empty.factor_base_generation_basis() ==
           silex::ClassGroupGenerationBasis::none);
    assert(!empty.factor_base_generation_certification_bound(
            sflint::FmpzRef(value)));
    assert(empty.class_unit_completeness_certification() ==
           silex::CertificationMode::unknown);
    assert(empty.class_unit_completeness_basis() ==
           silex::ClassUnitCompletenessBasis::none);
    return 0;
}

struct GenerationRequirementLogCounts {
    // Factor-base builds that recorded the twin-class requirement.
    slong recorded = 0;
    // Builds that took it from the class/unit transaction instead of
    // evaluating it; recorded - kept counts the evaluations.
    slong kept = 0;
    // be_honest checks that used the recorded requirement.
    slong reused = 0;
};

void count_generation_requirement_logs(void* user,
                                       silex::DiagnosticsModule,
                                       silex::LogLevel,
                                       const char*,
                                       const char* message,
                                       const char*) noexcept {
    auto* counts = static_cast<GenerationRequirementLogCounts*>(user);
    if (message == nullptr) {
        return;
    }
    if (std::strcmp(message,
                    "generation requirement zimmert_twin_class, "
                    "different kor1_generation") == 0) {
        ++counts->recorded;
    } else if (std::strcmp(message,
                           "reusing the transaction generation "
                           "requirement") == 0) {
        ++counts->kept;
    } else if (std::strcmp(message,
                           "be_honest using the recorded generation "
                           "requirement") == 0) {
        ++counts->reused;
    }
}

void attach_generation_requirement_counter(
        silex::DiagnosticsContext& diagnostics,
        GenerationRequirementLogCounts& counts) {
    silex::diagnostics_context_init(diagnostics);
    silex::diagnostics_set_logging(
            diagnostics, silex::LogLevel::detail,
            silex::diagnostics_module_bit(
                    silex::DiagnosticsModule::class_group),
            count_generation_requirement_logs, &counts);
}

// A proven class/unit run evaluates the twin-class generation requirement
// (Zimmert's G) once; the be_honest check reuses the requirement recorded
// with the factor base instead of evaluating G again.
int test_honesty_reuses_recorded_generation_requirement() {
    silex::NumberField field = cubic_field(1, 200);
    silex::Order equation_order = silex::test::equation_order(field);
    silex::Order maximal_order(field);
    assert(maximal_order.maximal_order(equation_order));
    sflint::Fmpz minkowski;
    assert(silex::factor_base_class_group_bound(sflint::FmpzRef(minkowski),
                                               maximal_order));

    GenerationRequirementLogCounts counts;
    silex::DiagnosticsContext diagnostics;
    attach_generation_requirement_counter(diagnostics, counts);

    silex::ClassGroupComputeOptions options;
    options.max_candidates = 5000;
    options.max_relations = 500;
    options.zeta_bf_max_cutoff = 20000;
    options.requested_certification = silex::CertificationMode::proven;
    options.diagnostics = &diagnostics;
    silex::ClassGroupContext context;
    silex::OrderUnitGroup units;
    assert(units.compute_with_class_group(
            context, maximal_order, sflint::FmpzConstRef(minkowski), options,
            128));
    assert(context.certification_status() ==
           silex::CertificationMode::proven);
    assert(context.factor_base_generation_basis() ==
           silex::ClassGroupGenerationBasis::zimmert_twin_class);
#if defined(SILEX_ENABLE_LOGGING) && SILEX_ENABLE_LOGGING
    assert(counts.recorded >= 1);
    assert(counts.recorded - counts.kept == 1);
    assert(counts.reused >= 1);
#else
    assert(counts.recorded == 0);
    assert(counts.kept == 0);
    assert(counts.reused == 0);
#endif

    using Access = silex::detail::ClassGroupRelationSearchAccess;
    // The recorded requirement is the one proven_generation_requirement
    // gives for the context's order.
    sflint::Fmpz expected;
    silex::detail::GenerationDifferentRoute route =
            silex::detail::GenerationDifferentRoute::none;
    assert(silex::detail::proven_generation_requirement(
            sflint::FmpzRef(expected), route, maximal_order));
    assert(route == silex::detail::GenerationDifferentRoute::kor1_generation);
    sflint::Fmpz recorded;
    assert(Access::recorded_generation_requirement(
            sflint::FmpzRef(recorded), context, maximal_order));
    assert(sflint::fmpz_equal(sflint::FmpzConstRef(recorded),
                              sflint::FmpzConstRef(expected)));

    // Another order, even the maximal order of the same field, is not the
    // context's order: nothing is returned and `out` is left unchanged.
    silex::Order other_order(field);
    assert(other_order.maximal_order(equation_order));
    sflint::Fmpz sentinel;
    sflint::fmpz_set_si(sflint::FmpzRef(sentinel), -7);
    sflint::Fmpz untouched;
    sflint::fmpz_set_si(sflint::FmpzRef(untouched), -7);
    assert(!Access::recorded_generation_requirement(
            sflint::FmpzRef(untouched), context, other_order));
    assert(sflint::fmpz_equal(sflint::FmpzConstRef(untouched),
                              sflint::FmpzConstRef(sentinel)));

    // Without a factor base nothing is recorded.
    silex::ClassGroupContext empty(maximal_order);
    assert(!Access::recorded_generation_requirement(
            sflint::FmpzRef(untouched), empty, maximal_order));
    assert(sflint::fmpz_equal(sflint::FmpzConstRef(untouched),
                              sflint::FmpzConstRef(sentinel)));

    // set_factor_base installs a base without recording a requirement.
    const silex::FactorBase* base = context.factor_base();
    assert(base != nullptr);
    silex::ClassGroupContext installed(maximal_order);
    assert(installed.set_factor_base(*base));
    assert(installed.has_factor_base());
    assert(!Access::recorded_generation_requirement(
            sflint::FmpzRef(untouched), installed, maximal_order));
    assert(sflint::fmpz_equal(sflint::FmpzConstRef(untouched),
                              sflint::FmpzConstRef(sentinel)));
    return 0;
}

// Within one class/unit transaction a factor-base rebuild of the same order
// reuses the requirement of the first build instead of evaluating G again,
// while a build of another order (here another maximal order of the same
// field, with different data) evaluates it and replaces the kept value;
// without a transaction each build evaluates it.
int test_transaction_keeps_generation_requirement() {
    silex::NumberField field = cubic_field(1, 200);
    silex::Order equation_order = silex::test::equation_order(field);
    silex::Order maximal_order(field);
    assert(maximal_order.maximal_order(equation_order));
    sflint::Fmpz expected;
    silex::detail::GenerationDifferentRoute route =
            silex::detail::GenerationDifferentRoute::none;
    assert(silex::detail::proven_generation_requirement(
            sflint::FmpzRef(expected), route, maximal_order));
    assert(route == silex::detail::GenerationDifferentRoute::kor1_generation);
    sflint::Fmpz small_bound;
    sflint::Fmpz large_bound;
    sflint::fmpz_set_si(sflint::FmpzRef(small_bound), 7);
    sflint::fmpz_set_si(sflint::FmpzRef(large_bound), 11);

    using Access = silex::detail::ClassGroupRelationSearchAccess;
    for (const bool attach_transaction : {false, true}) {
        GenerationRequirementLogCounts counts;
        silex::DiagnosticsContext diagnostics;
        attach_generation_requirement_counter(diagnostics, counts);
        silex::detail::ClassUnitTransactionReport audit;
        audit.reset();
        silex::detail::ClassUnitTransactionContext run_context{
                audit, nullptr, {}, {}, false};
        silex::ClassGroupContext context(maximal_order);
        context.set_diagnostics(&diagnostics);
        if (attach_transaction) {
            silex::detail::ClassUnitTransactionAccess::set_run_context(
                    context, &run_context);
        }
        assert(context.build_factor_base(sflint::FmpzConstRef(small_bound)));
        assert(context.build_factor_base(sflint::FmpzConstRef(large_bound)));
        sflint::Fmpz recorded;
        assert(Access::recorded_generation_requirement(
                sflint::FmpzRef(recorded), context, maximal_order));
        assert(sflint::fmpz_equal(sflint::FmpzConstRef(recorded),
                                  sflint::FmpzConstRef(expected)));
        if (attach_transaction) {
            assert(run_context.generation_requirement.order.has_same_data(
                    maximal_order));
        }

        // A build of another order does not reuse the kept requirement: it
        // evaluates G, gets the same value, and becomes the kept order.
        silex::Order other_order(field);
        assert(other_order.maximal_order(equation_order));
        assert(!other_order.has_same_data(maximal_order));
        silex::ClassGroupContext other_context(other_order);
        other_context.set_diagnostics(&diagnostics);
        if (attach_transaction) {
            silex::detail::ClassUnitTransactionAccess::set_run_context(
                    other_context, &run_context);
        }
        assert(other_context.build_factor_base(
                sflint::FmpzConstRef(small_bound)));
        sflint::Fmpz other_recorded;
        assert(Access::recorded_generation_requirement(
                sflint::FmpzRef(other_recorded), other_context, other_order));
        assert(sflint::fmpz_equal(sflint::FmpzConstRef(other_recorded),
                                  sflint::FmpzConstRef(expected)));
        if (attach_transaction) {
            assert(run_context.generation_requirement.order.has_same_data(
                    other_order));
            assert(!run_context.generation_requirement.order.has_same_data(
                    maximal_order));
            silex::detail::ClassUnitTransactionAccess::set_run_context(
                    other_context, nullptr);
            silex::detail::ClassUnitTransactionAccess::set_run_context(
                    context, nullptr);
        }
#if defined(SILEX_ENABLE_LOGGING) && SILEX_ENABLE_LOGGING
        assert(counts.recorded == 3);
        assert(counts.kept == (attach_transaction ? 1 : 0));
#else
        assert(counts.recorded == 0);
        assert(counts.kept == 0);
#endif
    }
    return 0;
}

// The GRH generation bound falls back to Bach's bound alone when the
// Belabas-Diaz y Diaz-Friedman criterion cannot be computed or decided, and
// the theorem that gave the bound reaches the grh record through the policy.
int test_grh_generation_bound_bach_fallback() {
    // 4x^3 + x + 100 defines the field of x^3 + x + 200 (its root is half a
    // root of x^3 + x + 200), so |D| = 1080004 for both presentations.  The
    // residue-degree route of the BDF criterion needs a monic integral
    // defining polynomial, so for the non-monic presentation BDF cannot be
    // computed and the bound is Bach's alone: ceil(12 log^2 1080004) = 2317
    // (Bach 1990, Theorem 4).  The monic presentation keeps the BDF bound 19.
    silex::NumberField monic_field = cubic_field(1, 200);
    silex::Order monic_equation = silex::test::equation_order(monic_field);
    silex::Order monic_maximal(monic_field);
    assert(monic_maximal.maximal_order(monic_equation));
    sflint::Fmpz bound;
    bool bach_selected = true;
    assert(silex::detail::grh_factor_base_bound_with_diagnostics(
            sflint::FmpzRef(bound), monic_maximal, nullptr, &bach_selected));
    assert(sflint::fmpz_equal_si(bound, 19));
    assert(!bach_selected);

    sflint::FmpqPoly nonmonic_polynomial;
    sflint::fmpq_poly_zero(nonmonic_polynomial);
    sflint::fmpq_poly_set_coeff_si(nonmonic_polynomial, 3, 4);
    sflint::fmpq_poly_set_coeff_si(nonmonic_polynomial, 1, 1);
    sflint::fmpq_poly_set_coeff_si(nonmonic_polynomial, 0, 100);
    silex::NumberField nonmonic_field = silex::test::field_by_polynomial(
            sflint::FmpqPolyConstRef(nonmonic_polynomial));
    // Z[2 beta] = Z[alpha], with basis 1, 2 beta, 4 beta^2.
    sflint::FmpqMat alpha_basis(3, 3);
    fmpq_set_si(fmpq_mat_entry(alpha_basis.raw(), 0, 0), 1, 1);
    fmpq_set_si(fmpq_mat_entry(alpha_basis.raw(), 1, 1), 2, 1);
    fmpq_set_si(fmpq_mat_entry(alpha_basis.raw(), 2, 2), 4, 1);
    silex::Order alpha_order = silex::Order::from_basis(
            nonmonic_field, sflint::FmpqMatConstRef(alpha_basis));
    assert(alpha_order.is_defined());
    silex::Order nonmonic_maximal(nonmonic_field);
    assert(nonmonic_maximal.maximal_order(alpha_order));
    sflint::Fmpz discriminant;
    assert(nonmonic_maximal.discriminant(sflint::FmpzRef(discriminant)));
    assert(sflint::fmpz_equal_si(discriminant, -1080004));
    bach_selected = false;
    assert(silex::detail::grh_factor_base_bound_with_diagnostics(
            sflint::FmpzRef(bound), nonmonic_maximal, nullptr,
            &bach_selected));
    assert(sflint::fmpz_equal_si(bound, 2317));
    assert(bach_selected);

    // A grh request on the non-monic presentation still fails closed, since
    // prime decomposition (and so the norm-bounded factor base) also needs a
    // monic integral defining polynomial.  The bound above now succeeds, so
    // the request still fails at policy selection, in the factor-base probe.
    // The failure publishes nothing.
    silex::FactorBase failed_probe_base;
    assert(!silex::detail::grh_factor_base_bound(bound, nonmonic_maximal,
                                                 nullptr, nullptr, nullptr,
                                                 &failed_probe_base));
    assert(!failed_probe_base.is_defined());
    silex::ClassGroupComputeOptions options;
    options.max_candidates = 5000;
    options.max_relations = 500;
    options.zeta_bf_max_cutoff = 20000;
    options.requested_certification = silex::CertificationMode::grh;
    {
        sflint::Fmpz requested_bound;
        sflint::fmpz_set_ui(sflint::FmpzRef(requested_bound), 500);
        silex::ClassGroupContext class_group;
        silex::OrderUnitGroup units;
        silex::detail::ClassUnitTransactionReport audit;
        assert(!silex::detail::compute_class_unit_transaction(
                units, class_group, nonmonic_maximal,
                sflint::FmpzConstRef(requested_bound), options, 128, audit));
        assert(audit.failure_stage ==
               silex::detail::ClassUnitStage::factor_base_bound);
        assert(!audit.policy.selected);
        assert(!audit.final_result_published);
        assert(audit.class_group_certification ==
               silex::CertificationMode::unknown);
        assert(audit.unit_group_certification ==
               silex::CertificationMode::unknown);
        assert(!class_group.has_factor_base());
        assert(!class_group.has_presentation());
        assert(!units.is_set());
    }

    // End to end through the policy: x^2 + x + 4 (D = -15, class group
    // Z/2).  The BDF bound is 5, the smallest integer cutoff where the
    // criterion holds, below Bach's bound ceil(6 log^2 15) = 45 (Bach 1990,
    // Theorem 4 and the remark following it), so the grh policy records
    // basis bdf with bound 5, and the class group's GRH generation record
    // carries it.  (Before the BDF search reached integer resolution it never
    // returned less than 50 and this field took Bach's bound; with the exact
    // cutoff no field small enough to test has Bach's bound below the BDF
    // bound, so the bach record is checked directly in
    // test_grh_provenance_records.)  The base is built to 80, the bound 5
    // doubled until the base has more than 20 prime ideals.  The base also
    // reaches the Minkowski-type bound of so small a field,
    // so the public generation basis is the unconditional one.
    silex::NumberField quadratic = shifted_quadratic_field(1, 4);
    silex::Order quadratic_equation = silex::test::equation_order(quadratic);
    silex::Order quadratic_maximal(quadratic);
    assert(quadratic_maximal.maximal_order(quadratic_equation));
    sflint::Fmpz minkowski;
    assert(silex::factor_base_class_group_bound(sflint::FmpzRef(minkowski),
                                               quadratic_maximal));
    silex::ClassGroupGenerationBasis basis =
            silex::ClassGroupGenerationBasis::none;
    sflint::Fmpz generation_bound;
    assert(silex::detail::grh_factor_base_bound(
            bound, quadratic_maximal, nullptr, &generation_bound, &basis));
    assert(basis == silex::ClassGroupGenerationBasis::bdf);
    assert(sflint::fmpz_equal_si(generation_bound, 5));
    assert(sflint::fmpz_equal_si(bound, 80));
    // The probe base handed out with the bound is the norm-bounded base at
    // that bound, the one the transaction's strict search build takes over.
    silex::FactorBase probe_base;
    sflint::Fmpz probe_bound;
    assert(silex::detail::grh_factor_base_bound(probe_bound,
                                                quadratic_maximal, nullptr,
                                                nullptr, nullptr,
                                                &probe_base));
    assert(sflint::fmpz_equal(sflint::FmpzConstRef(probe_bound),
                              sflint::FmpzConstRef(bound)));
    silex::FactorBase rebuilt_base(quadratic_maximal);
    assert(rebuilt_base.build_prime_ideal_norm_bounded(
            sflint::FmpzConstRef(bound)));
    assert(probe_base.length() > 20);
    assert(probe_base.equal(rebuilt_base));

    // The transaction takes the probe base over only for a matching order
    // and bound; every other case yields nullptr (a fresh build).
    {
        silex::detail::ClassUnitTransactionReport takeover_audit;
        silex::detail::ClassUnitTransactionContext takeover{takeover_audit, nullptr, {}, {}, false};
        sflint::Fmpz other_bound;
        sflint::fmpz_set_ui(sflint::FmpzRef(other_bound), 81);
        silex::Order other_order(quadratic);
        assert(other_order.maximal_order(quadratic_equation));
        assert(silex::detail::grh_norm_bounded_base_for(
                       nullptr, quadratic_maximal,
                       sflint::FmpzConstRef(bound)) == nullptr);
        // Nothing stored yet.
        assert(silex::detail::grh_norm_bounded_base_for(
                       &takeover, quadratic_maximal,
                       sflint::FmpzConstRef(bound)) == nullptr);
        takeover.grh_norm_bounded_base = &probe_base;
        takeover.grh_norm_bounded_base_bound = &probe_bound;
        assert(silex::detail::grh_norm_bounded_base_for(
                       &takeover, quadratic_maximal,
                       sflint::FmpzConstRef(bound)) == &probe_base);
        assert(silex::detail::grh_norm_bounded_base_for(
                       &takeover, quadratic_maximal,
                       sflint::FmpzConstRef(other_bound)) == nullptr);
        assert(silex::detail::grh_norm_bounded_base_for(
                       &takeover, other_order,
                       sflint::FmpzConstRef(bound)) == nullptr);
        // A taken (cleared) base is not handed out again.
        silex::FactorBase taken;
        takeover.grh_norm_bounded_base = &taken;
        assert(silex::detail::grh_norm_bounded_base_for(
                       &takeover, quadratic_maximal,
                       sflint::FmpzConstRef(bound)) == nullptr);
        takeover.grh_norm_bounded_base = &probe_base;
        takeover.grh_norm_bounded_base_bound = nullptr;
        assert(silex::detail::grh_norm_bounded_base_for(
                       &takeover, quadratic_maximal,
                       sflint::FmpzConstRef(bound)) == nullptr);
    }

    silex::ClassGroupContext class_group;
    silex::OrderUnitGroup units;
    silex::detail::ClassUnitTransactionReport audit;
    assert(silex::detail::compute_class_unit_transaction(
            units, class_group, quadratic_maximal,
            sflint::FmpzConstRef(minkowski), options, 128, audit));
    assert(audit.final_result_published);
    assert(audit.policy.factor_base_bound ==
           silex::detail::NativeFactorBaseBoundStrategy::grh);
    assert(audit.policy.grh_generation_basis ==
           silex::ClassGroupGenerationBasis::bdf);
    assert(sflint::fmpz_equal_si(audit.policy.grh_generation_bound, 5));
    assert(class_group.certification_status() ==
           silex::CertificationMode::grh);
    assert(units.certification_status() == silex::CertificationMode::grh);
    sflint::Fmpz class_order;
    assert(class_group.order(sflint::FmpzRef(class_order)));
    assert(sflint::fmpz_equal_si(class_order, 2));
    assert(CertificationAccess::grh_factor_base_generation_covered(
            class_group));
    assert(CertificationAccess::grh_factor_base_generation_basis(
                   class_group) == silex::ClassGroupGenerationBasis::bdf);
    assert(class_group.factor_base_generation_basis() ==
           silex::ClassGroupGenerationBasis::minkowski_type);
    return 0;
}

// Proven generation on Zimmert's twin-class bound needs no hypothesis on
// the class of the different (GB-kor1-generation).  Two more presentations
// of the field of x^3 + x + 200 (class group Z/2, Minkowski-type bound 295,
// twin-class bound 263): x^3 + 25 x + 25000 (theta = 5 alpha, index 125,
// primes above 5 of norm 5) and x^3 + 361 x + 1371800 (theta = 19 alpha, a
// prime of norm 361 above 19, which formerly kept the Minkowski-type bound)
// both take requirement 263.  The class group is the same in every
// presentation.
int test_twin_class_generation_routes() {
    struct Row {
        slong c1;
        slong c0;
        slong requirement;
        silex::ClassGroupGenerationBasis basis;
        silex::detail::GenerationDifferentRoute route;
    };
    const Row rows[] = {
            {25, 25000, 263,
             silex::ClassGroupGenerationBasis::zimmert_twin_class,
             silex::detail::GenerationDifferentRoute::kor1_generation},
            {361, 1371800, 263,
             silex::ClassGroupGenerationBasis::zimmert_twin_class,
             silex::detail::GenerationDifferentRoute::kor1_generation},
    };
    for (const Row& row : rows) {
        silex::NumberField field = cubic_field(row.c1, row.c0);
        silex::Order equation_order = silex::test::equation_order(field);
        silex::Order maximal_order(field);
        assert(maximal_order.maximal_order(equation_order));
        sflint::Fmpz minkowski;
        assert(silex::factor_base_class_group_bound(
                sflint::FmpzRef(minkowski), maximal_order));
        assert(sflint::fmpz_equal_si(minkowski, 295));

        silex::ClassGroupComputeOptions options;
        options.max_candidates = 5000;
        options.max_relations = 500;
        options.zeta_bf_max_cutoff = 20000;
        options.requested_certification = silex::CertificationMode::proven;
        silex::ClassGroupContext proven;
        silex::OrderUnitGroup units;
        assert(units.compute_with_class_group(
                proven, maximal_order, sflint::FmpzConstRef(minkowski),
                options, 128));
        assert(proven.certification_status() ==
               silex::CertificationMode::proven);
        sflint::Fmpz value;
        assert(proven.order(sflint::FmpzRef(value)));
        assert(sflint::fmpz_equal_si(value, 2));
        assert(proven.factor_base_generation_basis() == row.basis);
        assert(CertificationAccess::factor_base_generation_different_route(
                       proven) == row.route);
        assert(proven.factor_base_generation_bound(sflint::FmpzRef(value)));
        assert(sflint::fmpz_equal_si(value, row.requirement));
        assert(proven.factor_base_generation_certification_bound(
                sflint::FmpzRef(value)));
        assert(sflint::fmpz_equal_si(value, row.requirement));
    }
    return 0;
}

// A `proven` imaginary quadratic request whose base up to the generation
// bound would exceed the relation module limit keeps its compact base and
// is certified by the structure certificate
// (ClassGroupGenerationBasis::structure_certificate).  The limit is lowered
// by the test hook so two small fields with non-cyclic class groups take
// that route: D = -4027 (Z/3 x Z/3, one ell = 3 combination step over two
// forms) and D = -20155 (Z/4 x Z/4).  The class group equals the one
// certified by the generation bound, and no generation bound is published.
int test_imaginary_quadratic_structure_certificate_route() {
    struct Row {
        slong radicand;
        slong discriminant;
        std::vector<slong> invariants;
    };
    const Row rows[] = {
            {-4027, -4027, {3, 3}},
            {-20155, -20155, {4, 4}},
    };
    for (const Row& row : rows) {
        silex::NumberField field = quadratic_field(row.radicand);
        silex::Order equation_order = silex::test::equation_order(field);
        silex::Order maximal_order(field);
        assert(maximal_order.maximal_order(equation_order));
        sflint::Fmpz bound;
        assert(silex::factor_base_class_group_bound(
                sflint::FmpzRef(bound), maximal_order));
        sflint::Fmpz discriminant;
        assert(set_fmpz_si(discriminant, row.discriminant));
        sflint::Fmpz class_number;
        fmpz_one(class_number.raw());
        for (slong invariant : row.invariants) {
            fmpz_mul_si(class_number.raw(), class_number.raw(), invariant);
        }

        silex::ClassGroupComputeOptions options;
        options.max_candidates = 5000;
        options.max_relations = 500;
        options.requested_certification = silex::CertificationMode::proven;

        silex::ClassGroupContext reference;
        silex::OrderUnitGroup reference_units;
        assert(reference_units.compute_with_class_group(
                reference, maximal_order, sflint::FmpzConstRef(bound),
                options, 128));
        assert(reference.certification_status() ==
               silex::CertificationMode::proven);
        assert(reference.factor_base_generation_basis() !=
               silex::ClassGroupGenerationBasis::structure_certificate);

        silex::detail::TestHookAccess::
                set_quadratic_structure_certificate_column_limit(
                        1);
        silex::ClassGroupContext forced;
        silex::OrderUnitGroup forced_units;
        const bool computed = forced_units.compute_with_class_group(
                forced, maximal_order, sflint::FmpzConstRef(bound), options,
                128);
        silex::detail::TestHookAccess::
                set_quadratic_structure_certificate_column_limit(
                        0);
        assert(computed);
        assert(forced.certification_status() ==
               silex::CertificationMode::proven);
        assert(forced_units.certification_status() ==
               silex::CertificationMode::proven);
        assert(forced.factor_base_generation_certification() ==
               silex::CertificationMode::proven);
        assert(forced.factor_base_generation_basis() ==
               silex::ClassGroupGenerationBasis::structure_certificate);
        assert(forced.factor_base_generation_status() !=
               silex::ProofState::verified);
        sflint::Fmpz value;
        assert(!forced.factor_base_generation_certification_bound(
                sflint::FmpzRef(value)));
        assert(forced.class_unit_completeness_certification() ==
               silex::CertificationMode::proven);
        assert(forced.class_unit_completeness_basis() ==
               silex::ClassUnitCompletenessBasis::unconditional_certification);
        assert(forced.relation_saturation_status() ==
               silex::ProofState::verified);

        assert(forced.invariant_count() ==
               static_cast<slong>(row.invariants.size()));
        assert(reference.invariant_count() == forced.invariant_count());
        for (slong j = 0; j < forced.invariant_count(); ++j) {
            assert(forced.invariant(sflint::FmpzRef(value), j));
            assert(sflint::fmpz_equal_si(
                    value, row.invariants[static_cast<std::size_t>(j)]));
            assert(reference.invariant(sflint::FmpzRef(value), j));
            assert(sflint::fmpz_equal_si(
                    value, row.invariants[static_cast<std::size_t>(j)]));
        }

        // The certificate itself, without recording: it passes against
        // the exact class number and fails against any other order.
        assert(CertificationAccess::imaginary_quadratic_structure_certificate(
                forced, sflint::FmpzConstRef(discriminant),
                sflint::FmpzConstRef(class_number), false));
        assert(CertificationAccess::imaginary_quadratic_structure_certificate(
                reference, sflint::FmpzConstRef(discriminant),
                sflint::FmpzConstRef(class_number), false));
        sflint::Fmpz doubled;
        fmpz_mul_ui(doubled.raw(), class_number.raw(), 2);
        assert(!CertificationAccess::imaginary_quadratic_structure_certificate(
                forced, sflint::FmpzConstRef(discriminant),
                sflint::FmpzConstRef(doubled), false));
    }
    return 0;
}

// The proven witness step for x^2 + 10000019 reduces binary forms above the
// fast reduction switch (more than 9000 bits).  Every published relation
// generator must factor to exactly its relation row.
int test_imaginary_quadratic_proven_large_witness_forms() {
    silex::NumberField field = shifted_quadratic_field(0, 10000019);
    silex::Order equation_order = silex::test::equation_order(field);
    silex::Order maximal_order(field);
    assert(maximal_order.maximal_order(equation_order));
    sflint::Fmpz bound;
    assert(silex::factor_base_class_group_bound(sflint::FmpzRef(bound),
                                                maximal_order));

    silex::ClassGroupComputeOptions options;
    options.requested_certification = silex::CertificationMode::proven;
    silex::ClassGroupContext class_group;
    silex::OrderUnitGroup units;
    assert(units.compute_with_class_group(class_group, maximal_order,
                                          sflint::FmpzConstRef(bound),
                                          options, 128));
    assert(class_group.certification_status() ==
           silex::CertificationMode::proven);
    assert(class_group.relation_count() > 0);
    assert(context_relation_rows_match_exact_generators(class_group));
    return 0;
}

// A relation lattice of index h does not prove that the factor base
// generates the class group (the Cl(-199) example of the structure
// certificate's design).  D = -4363 has class group Z/9; 2, 3, 5 and 7 are
// inert and 11 = P Pbar splits with P of order 3: P^3 = (alpha),
// alpha = (31 + sqrt(-4363)) / 2 of norm 11^3.  The base up to 11 is
// {(2), (3), (5), (7), P, Pbar} (or its orientation), and the true
// relations (2), (3), (5), (7), (11) and alpha^3 (P^9) have index 9 = h, so
// the presentation is Z/9 generated by P.  Its order is h and g^9 is
// principal, but g^3 = P^3 is principal too, so the ell = 3 step rejects
// it.
int test_imaginary_quadratic_structure_certificate_rejects_subgroup() {
    silex::NumberField field = quadratic_field(-4363);
    silex::Order equation_order = silex::test::equation_order(field);
    silex::Order maximal_order(field);
    assert(maximal_order.maximal_order(equation_order));

    silex::ClassGroupContext context(maximal_order);
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 11));
    assert(context.build_factor_base(sflint::FmpzConstRef(bound)));

    silex::Element theta(field);
    silex::Element shifted(field);
    silex::Element alpha(field);
    silex::Element alpha_cubed(field);
    sflint::Fmpz three;
    assert(set_fmpz_si(three, 3));
    assert(theta.gen() && shifted.add_si(theta, 31) &&
           alpha.scalar_div_si(shifted, 2) &&
           alpha_cubed.pow_fmpz(alpha, sflint::FmpzConstRef(three)));
    for (slong rational : {2, 3, 5, 7, 11}) {
        silex::Element generator(field);
        assert(generator.set_si(rational));
        assert(context.try_append_generator_relation(generator));
    }
    assert(context.try_append_generator_relation(alpha_cubed));
    assert(context.publish_presentation());

    sflint::Fmpz value;
    assert(context.order(sflint::FmpzRef(value)));
    assert(sflint::fmpz_equal_si(value, 9));
    assert(context.invariant_count() == 1);
    sflint::Fmpz discriminant;
    assert(set_fmpz_si(discriminant, -4363));
    assert(!CertificationAccess::imaginary_quadratic_structure_certificate(
            context, sflint::FmpzConstRef(discriminant),
            sflint::FmpzConstRef(value), false));
    return 0;
}

// A factor base with more generators than the relation modules allow
// (2^14) is refused before their dense mod-p matrices are allocated, the
// same way on every machine: the context keeps no base, and an attached
// class/unit transaction names the reason factor_base_size_limit_exceeded
// until the next attempt clears it or a later base within the limit is
// built.
int test_factor_base_size_limit_fails_closed() {
    silex::NumberField field = degree_one_field();
    silex::Order order = silex::test::equation_order(field);
    // pi(200000) = 17984 primes of Q, one prime ideal each.
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 200000));
    silex::FactorBase base(order);
    assert(base.is_defined() &&
           base.build_prime_ideal_norm_bounded(sflint::FmpzConstRef(bound)));
    assert(base.length() > (WORD(1) << 14));

    silex::ClassGroupContext detached(order);
    assert(!detached.set_factor_base(base));
    assert(!detached.has_factor_base());

    silex::detail::ClassUnitTransactionReport audit;
    silex::detail::ClassUnitTransactionContext transaction{
            audit, nullptr, {}, {}, false};
    silex::ClassGroupContext context(order);
    silex::detail::ClassUnitTransactionAccess::set_run_context(
            context, &transaction);
    assert(!context.build_factor_base(sflint::FmpzConstRef(bound)));
    assert(!context.has_factor_base());
    assert(audit.factor_base_size_limit_exceeded);
    assert(std::strcmp(
                   silex::detail::class_unit_computation_failure_reason(
                           audit),
                   "factor_base_size_limit_exceeded") == 0);
    silex::detail::ClassGroupRelationSearchAccess::
            clear_factor_base_honesty_failure(context);
    assert(!audit.factor_base_size_limit_exceeded);
    assert(std::strcmp(
                   silex::detail::class_unit_computation_failure_reason(
                           audit),
                   "class_unit_computation_failed") == 0);
    assert(!context.set_factor_base(base));
    assert(audit.factor_base_size_limit_exceeded);
    // A later base within the limit clears the flag, so a failure after it
    // is not reported as the earlier size-limit refusal.
    sflint::Fmpz small_bound;
    assert(set_fmpz_si(small_bound, 100));
    assert(context.build_factor_base(sflint::FmpzConstRef(small_bound)));
    assert(context.has_factor_base());
    assert(!audit.factor_base_size_limit_exceeded);
    assert(std::strcmp(
                   silex::detail::class_unit_computation_failure_reason(
                           audit),
                   "class_unit_computation_failed") == 0);
    silex::detail::ClassUnitTransactionAccess::set_run_context(context,
                                                               nullptr);
    return 0;
}

// A grh class/unit transaction whose relation-search factor base exceeds
// the relation module size limit publishes the documented reason
// factor_base_size_limit_exceeded.  The relation search of a field of
// degree at least 2 builds its base on a fresh candidate context with no
// transaction attached, so the run's transaction is passed to the size
// check.  Q(sqrt(p)), p = 10^130 + 1771 (a prime, 3 mod 4): the GRH base has
// more than 2^14 generators.
int test_grh_relation_search_size_limit_reason() {
    sflint::Fmpz p;
    sflint::fmpz_set_ui(sflint::FmpzRef(p), 10);
    sflint::fmpz_pow_ui(sflint::FmpzRef(p), sflint::FmpzConstRef(p), 130);
    sflint::fmpz_add_ui(sflint::FmpzRef(p), sflint::FmpzConstRef(p), 1771);
    sflint::FmpqPoly polynomial;
    sflint::fmpq_poly_zero(polynomial);
    sflint::fmpq_poly_set_coeff_si(polynomial, 2, 1);
    sflint::fmpz_neg(sflint::FmpzRef(p), sflint::FmpzConstRef(p));
    fmpq_poly_set_coeff_fmpz(polynomial.raw(), 0, p.raw());
    silex::NumberField field = silex::test::field_by_polynomial(
            sflint::FmpqPolyConstRef(polynomial));
    silex::Order equation = silex::test::equation_order(field);
    silex::Order order(field);
    assert(order.maximal_order(equation));

    sflint::Fmpz bound;
    assert(silex::factor_base_class_group_bound(sflint::FmpzRef(bound),
                                                order));
    silex::ClassGroupComputeOptions options;
    options.requested_certification = silex::CertificationMode::grh;
    silex::ClassGroupContext class_group;
    silex::OrderUnitGroup units;
    silex::detail::ClassUnitTransactionReport audit;
    assert(!silex::detail::compute_class_unit_transaction(
            units, class_group, order, sflint::FmpzConstRef(bound), options,
            128, audit));
    assert(audit.policy.selected);
    assert(audit.factor_base_size_limit_exceeded);
    assert(audit.failure_reason != nullptr &&
           std::strcmp(audit.failure_reason,
                       "factor_base_size_limit_exceeded") == 0);
    assert(!audit.final_result_published);
    assert(!class_group.has_presentation());
    assert(!units.is_set());
    return 0;
}

// The two index routes of a rank-zero or quadratic class/unit pair compare
// the candidate with the same normalization as the value they test against.
// The analytic route divides the candidate product h_cand R_cand
// (OrderUnitGroup::class_regulator_product, without w) by the zeta value
// res w sqrt|D| / (2^r1 (2 pi)^r2) = h R (class_regulator_product_from_
// residue, src/zeta/zeta.cpp), so w enters only the analytic side, where
// the class number formula puts it.  The exact imaginary-quadratic route
// divides h_cand by h(D), the number of reduced primitive forms of the
// fundamental discriminant D (every form of a fundamental discriminant is
// primitive), which is the class number of the maximal order.  On proven
// pairs with w = 4, w = 6, h = 3, a real quadratic and a mixed-signature
// cubic field, the candidate product lies in the zeta value, the exact route
// gives index one, the analytic accessor gives its conservative bound 2, and
// the zeta value matches an independent h R.  Q(sqrt(-11)) = Q[x]/(x^2 + 11)
// has polynomial discriminant -44 (h(-44) = 3) but field discriminant -11
// (h = 1), so reading D from the equation order changes the exact index to 3
// and the zeta value by a factor of 2.
int test_class_unit_index_routes_share_normalization() {
    struct Case {
        silex::NumberField field;
        slong class_number;
        slong torsion;
        bool exact_quadratic;
    };
    std::vector<Case> cases;
    cases.push_back({quadratic_field(-1), 1, 4, true});
    cases.push_back({shifted_quadratic_field(-1, 1), 1, 6, true});
    cases.push_back({shifted_quadratic_field(-1, 6), 3, 2, true});
    cases.push_back({quadratic_field(10), 2, 2, false});
    cases.push_back({cubic_field(0, -2), 1, 2, false});
    cases.push_back({quadratic_field(-11), 1, 2, true});

    const slong precision = 256;
    for (Case& item : cases) {
        silex::Order equation = silex::test::equation_order(item.field);
        silex::Order order(item.field);
        assert(order.maximal_order(equation));
        sflint::Fmpz bound;
        assert(silex::factor_base_class_group_bound(sflint::FmpzRef(bound),
                                                   order));
        if (sflint::fmpz_cmp_ui(sflint::FmpzConstRef(bound), 2) < 0) {
            sflint::fmpz_set_ui(sflint::FmpzRef(bound), 2);
        }
        silex::ClassGroupComputeOptions options;
        options.max_candidates = 5000;
        options.max_relations = 500;
        options.requested_certification = silex::CertificationMode::proven;
        silex::ClassGroupContext context;
        silex::OrderUnitGroup units;
        assert(units.compute_with_class_group(
                context, order, sflint::FmpzConstRef(bound), options,
                128));
        assert(context.certification_status() ==
               silex::CertificationMode::proven);
        assert(units.certification_status() ==
               silex::CertificationMode::proven);
        sflint::Fmpz value;
        assert(context.order(sflint::FmpzRef(value)));
        assert(sflint::fmpz_equal_si(value, item.class_number));
        assert(units.torsion_order(sflint::FmpzRef(value)));
        assert(sflint::fmpz_equal_si(value, item.torsion));

        sflint::Arb candidate;
        sflint::Arb analytic;
        assert(units.class_regulator_product(sflint::ArbRef(candidate),
                                             context, precision));
        assert(silex::zeta_class_regulator_product(
                sflint::ArbRef(analytic), order, precision));
        assert(::arb_overlaps(candidate.raw(), analytic.raw()) != 0);

        // Independent h R: h times log of a fundamental unit, 3 + sqrt(10)
        // for Q(sqrt(10)) and 1 + 2^(1/3) + 2^(2/3) for Q(2^(1/3)); R = 1
        // for the imaginary quadratic fields.
        sflint::Arb reference;
        if (item.exact_quadratic) {
            ::arb_set_si(reference.raw(), item.class_number);
        } else if (order.degree() == 2) {
            ::arb_sqrt_ui(reference.raw(), 10, precision);
            ::arb_add_ui(reference.raw(), reference.raw(), 3, precision);
            ::arb_log(reference.raw(), reference.raw(), precision);
            ::arb_mul_si(reference.raw(), reference.raw(),
                         item.class_number, precision);
        } else {
            sflint::Arb cube_root;
            ::arb_set_ui(cube_root.raw(), 2);
            ::arb_root_ui(cube_root.raw(), cube_root.raw(), 3, precision);
            ::arb_mul(reference.raw(), cube_root.raw(), cube_root.raw(),
                      precision);
            ::arb_add(reference.raw(), reference.raw(), cube_root.raw(),
                      precision);
            ::arb_add_ui(reference.raw(), reference.raw(), 1, precision);
            ::arb_log(reference.raw(), reference.raw(), precision);
            ::arb_mul_si(reference.raw(), reference.raw(),
                         item.class_number, precision);
        }
        assert(::arb_overlaps(analytic.raw(), reference.raw()) != 0);

        sflint::Fmpz index;
        assert(set_fmpz_si(index, 42));
        assert(units.class_regulator_index_bound(
                sflint::FmpzRef(index), context,
                sflint::ArbConstRef(analytic), precision));
        // The public accessor takes the ceiling of the upper endpoint of the
        // quotient enclosure and is conservative on purpose (order_unit.cpp),
        // so a true index one is reported as 2.  This pins that ceiling: a
        // quotient too large by a factor of 2 would give 3, and one too small
        // would fail closed.  The radius-independent check of the
        // normalization is the pair of overlap assertions above.
        assert(sflint::fmpz_equal_si(index, 2));

        if (item.exact_quadratic) {
            assert(set_fmpz_si(index, 42));
            assert(CertificationAccess::rank_zero_quadratic_class_index_bound(
                    sflint::FmpzRef(index), context, units,
                    silex::CertificationMode::proven));
            assert(sflint::fmpz_is_one(sflint::FmpzConstRef(index)));
            assert(context.certification_status() ==
                   silex::CertificationMode::proven);
        }
    }
    return 0;
}

// The exact imaginary-quadratic route has no clamp of its own: an h_cand
// below h is not divisible by h, so the route returns false and publishes
// nothing, and the analytic route fails closed on the same candidate
// (quotient h_cand / h = 1/2 < 1).  Q(sqrt(-14)) has h = 4.  The base up to
// 2 holds only the ramified prime above 2, of order 2 in the class group,
// and the relation (2) = p^2 gives h_cand = 2.  The GRH generation record
// for that base is written directly and is false: it stands for a wrong
// generation assumption, the case in which h_cand < h can occur.  A grh
// validation run then ends without accepting the pair.
int test_exact_quadratic_index_below_one_fails_closed() {
    silex::NumberField field = quadratic_field(-14);
    silex::Order equation = silex::test::equation_order(field);
    silex::Order order(field);
    assert(order.maximal_order(equation));
    assert(order.is_maximal());

    silex::OrderUnitGroup units;
    assert(units.compute(order));
    assert(units.certification_status() == silex::CertificationMode::proven);

    auto prepare = [&](silex::ClassGroupContext& context) noexcept {
        sflint::Fmpz bound;
        assert(set_fmpz_si(bound, 2));
        context = silex::ClassGroupContext(order);
        assert(context.build_factor_base(sflint::FmpzConstRef(bound)));
        const silex::FactorBase* base = context.factor_base();
        assert(base != nullptr);
        silex::Relation relation(*base);
        silex::Element two(field);
        assert(two.set_si(2));
        assert(relation.set_generator(two));
        assert(context.append_relation(relation));
        assert(context.publish_presentation());
        sflint::Fmpz class_order;
        assert(context.order(sflint::FmpzRef(class_order)));
        assert(sflint::fmpz_equal_si(class_order, 2));
        assert(CertificationAccess::record_grh_factor_base_generation(
                context, sflint::FmpzConstRef(bound),
                silex::ClassGroupGenerationBasis::bach));
        assert(CertificationAccess::grh_factor_base_generation_covered(
                context));
    };

    // Exact route: no index, nothing published.
    {
        silex::ClassGroupContext context;
        prepare(context);
        sflint::Fmpz index;
        assert(set_fmpz_si(index, 42));
        assert(!CertificationAccess::rank_zero_quadratic_class_index_bound(
                sflint::FmpzRef(index), context, units,
                silex::CertificationMode::grh));
        assert(sflint::fmpz_equal_si(index, 42));
        assert(context.certification_status() ==
               silex::CertificationMode::unknown);
        assert(context.class_unit_completeness_certification() ==
               silex::CertificationMode::unknown);

        // Analytic route on the same candidate: the zeta value is h = 4.
        sflint::Arb analytic;
        assert(silex::zeta_class_regulator_product(sflint::ArbRef(analytic),
                                                   order, 128));
        assert(::arb_contains_si(analytic.raw(), 4) != 0);
        assert(!units.class_regulator_index_bound(
                sflint::FmpzRef(index), context,
                sflint::ArbConstRef(analytic), 128));
        assert(sflint::fmpz_equal_si(index, 42));
    }

    // grh validation loop: neither route accepts the pair.
    {
        silex::ClassGroupContext context;
        prepare(context);
        silex::OrderUnitGroup loop_units;
        assert(loop_units.compute(order));
        silex::OrderUnitGroup scratch(order);
        silex::EmbeddingContext embeddings(field);
        silex::ClassGroupComputeOptions options;
        options.requested_certification = silex::CertificationMode::grh;
        options.max_relations = 64;
        silex::detail::AnalyticClassRegulatorCache analytic_cache;
        silex::detail::ValidateRefineSummary summary;
        assert(!silex::detail::try_validate_refine_loop(
                context, loop_units, scratch, order, options, embeddings,
                analytic_cache, summary, 128, false));
        assert(summary.outcome ==
               silex::detail::ValidateRefineOutcome::analytic_unavailable);
        assert(context.certification_status() ==
               silex::CertificationMode::unknown);
        assert(context.class_unit_completeness_certification() ==
               silex::CertificationMode::unknown);
        sflint::Fmpz class_order;
        assert(context.order(sflint::FmpzRef(class_order)));
        assert(sflint::fmpz_equal_si(class_order, 2));
    }
    return 0;
}

// End to end through the validation loop (try_validate_refine_loop): the
// exact imaginary-quadratic index is an unconditional saturation bound only
// when factor-base generation is checked to the required bound.  On the
// Q(sqrt(-23)) candidate with h_cand = 6, h = 3, a grh run assumes
// generation under GRH, takes the exact index 2, clears ell = 2 and then
// accepts index one; relation saturation ends `unavailable`, below
// `verified`.  The same candidate under a proven request checks generation
// first and ends `verified` and `proven`.  The grh generation record that
// the grh base build writes is written directly here for the hand-built
// base; primes of norm at most 3 do generate this class group (Minkowski
// bound (2 / pi) sqrt(23) < 3.1).
int test_validation_loop_exact_index_status_follows_request() {
    silex::NumberField field = shifted_quadratic_field(-1, 6);
    silex::Order equation = silex::test::equation_order(field);
    silex::Order order(field);
    assert(order.maximal_order(equation));
    assert(order.is_maximal());

    for (const silex::CertificationMode requested :
         {silex::CertificationMode::grh, silex::CertificationMode::proven}) {
        const bool grh = requested == silex::CertificationMode::grh;
        silex::ClassGroupContext context;
        prepare_minus_23_index_two_candidate(context, order);
        if (grh) {
            sflint::Fmpz grh_bound;
            assert(set_fmpz_si(grh_bound, 3));
            assert(CertificationAccess::record_grh_factor_base_generation(
                    context, sflint::FmpzConstRef(grh_bound),
                    silex::ClassGroupGenerationBasis::bach));
        }
        assert(context.factor_base_generation_checked_status() ==
               silex::ProofState::not_checked);

        silex::OrderUnitGroup units;
        assert(units.compute(order));
        silex::OrderUnitGroup scratch(order);
        silex::EmbeddingContext embeddings(field);
        silex::ClassGroupComputeOptions options;
        options.requested_certification = requested;
        options.max_relations = 64;
        silex::detail::AnalyticClassRegulatorCache analytic_cache;
        silex::detail::ValidateRefineSummary summary;
        assert(silex::detail::try_validate_refine_loop(
                context, units, scratch, order, options, embeddings,
                analytic_cache, summary, 128, false));
        assert(summary.outcome == silex::detail::ValidateRefineOutcome::proven);
        assert(summary.class_progress);
        sflint::Fmpz class_order;
        assert(context.order(sflint::FmpzRef(class_order)));
        assert(sflint::fmpz_equal_si(class_order, 3));

        if (grh) {
            // The caller publishes the grh labels; the saturation status
            // stays below `verified`.
            assert(context.certification_status() ==
                   silex::CertificationMode::unknown);
            assert(CertificationAccess::publish_grh_labels(context, units,
                                                           nullptr));
            assert(context.certification_status() ==
                   silex::CertificationMode::grh);
            assert(context.relation_saturation_status() ==
                   silex::ProofState::unavailable);
            assert(context.class_unit_completeness_certification() ==
                   silex::CertificationMode::proven);
            assert(context.class_unit_completeness_basis() ==
                   silex::ClassUnitCompletenessBasis::exact_class_number);
        } else {
            assert(context.certification_status() ==
                   silex::CertificationMode::proven);
            assert(context.relation_saturation_status() ==
                   silex::ProofState::verified);
            assert(units.certification_status() ==
                   silex::CertificationMode::proven);
        }
    }
    return 0;
}

// Asserts that two class/unit results report the same certification and
// provenance.
void assert_same_class_unit_provenance(const silex::ClassGroupContext& left,
                                       const silex::OrderUnitGroup& left_units,
                                       const silex::ClassGroupContext& right,
                                       const silex::OrderUnitGroup& right_units)
        noexcept {
    assert(left.certification_status() == right.certification_status());
    assert(left_units.certification_status() ==
           right_units.certification_status());
    assert(left.factor_base_generation_certification() ==
           right.factor_base_generation_certification());
    assert(left.factor_base_generation_basis() ==
           right.factor_base_generation_basis());
    sflint::Fmpz left_bound;
    sflint::Fmpz right_bound;
    const bool left_has_bound =
            left.factor_base_generation_certification_bound(
                    sflint::FmpzRef(left_bound));
    const bool right_has_bound =
            right.factor_base_generation_certification_bound(
                    sflint::FmpzRef(right_bound));
    assert(left_has_bound == right_has_bound);
    assert(!left_has_bound ||
           sflint::fmpz_equal(sflint::FmpzConstRef(left_bound),
                              sflint::FmpzConstRef(right_bound)));
    assert(left.factor_base_generation_checked_status() ==
           right.factor_base_generation_checked_status());
    assert(left.class_unit_completeness_certification() ==
           right.class_unit_completeness_certification());
    assert(left.class_unit_completeness_basis() ==
           right.class_unit_completeness_basis());
    assert(left.analytic_class_regulator_status() ==
           right.analytic_class_regulator_status());
    assert(left.analytic_class_regulator_certification() ==
           right.analytic_class_regulator_certification());
    assert(left.zeta_bf_proof_status() == right.zeta_bf_proof_status());
    assert(left.relation_saturation_status() ==
           right.relation_saturation_status());
    assert(left.unit_proof_status() == right.unit_proof_status());
    assert(left.regulator_proof_status() == right.regulator_proof_status());
}

// Reusing a context does not carry provenance from one result to the next.
// Q(sqrt(10)), h = 2.  The same context and unit group run grh, then
// proven, then grh again, and each result reports what a fresh run with that
// request reports.  A dependent relation appended after a grh acceptance
// leaves the record as it was (current behaviour).  A failed certification attempt
// inside a transaction (an index test against a wrong hR, which runs the
// generation check and sets the unit proof states before it fails) leaves
// every field as it was.
int test_class_unit_provenance_after_context_reuse() {
    silex::NumberField field = quadratic_field(10);
    silex::Order equation = silex::test::equation_order(field);
    silex::Order order(field);
    assert(order.maximal_order(equation));
    sflint::Fmpz bound;
    assert(silex::factor_base_class_group_bound(sflint::FmpzRef(bound),
                                               order));
    silex::ClassGroupComputeOptions options;
    options.zeta_bf_max_cutoff = 20000;

    auto run = [&](silex::ClassGroupContext& context,
                   silex::OrderUnitGroup& units,
                   silex::CertificationMode requested) noexcept {
        options.requested_certification = requested;
        assert(units.compute_with_class_group(
                context, order, sflint::FmpzConstRef(bound), options, 128));
        assert(context.certification_status() == requested);
    };

    silex::ClassGroupContext fresh_grh;
    silex::OrderUnitGroup fresh_grh_units;
    run(fresh_grh, fresh_grh_units, silex::CertificationMode::grh);
    assert(fresh_grh.class_unit_completeness_certification() ==
           silex::CertificationMode::grh);
    assert(fresh_grh.class_unit_completeness_basis() ==
           silex::ClassUnitCompletenessBasis::belabas_friedman);
    silex::ClassGroupContext fresh_proven;
    silex::OrderUnitGroup fresh_proven_units;
    run(fresh_proven, fresh_proven_units, silex::CertificationMode::proven);
    assert(fresh_proven.class_unit_completeness_certification() ==
           silex::CertificationMode::proven);

    silex::ClassGroupContext reused;
    silex::OrderUnitGroup reused_units;
    run(reused, reused_units, silex::CertificationMode::grh);
    assert_same_class_unit_provenance(reused, reused_units, fresh_grh,
                                      fresh_grh_units);
    run(reused, reused_units, silex::CertificationMode::proven);
    assert_same_class_unit_provenance(reused, reused_units, fresh_proven,
                                      fresh_proven_units);
    run(reused, reused_units, silex::CertificationMode::grh);
    assert_same_class_unit_provenance(reused, reused_units, fresh_grh,
                                      fresh_grh_units);

    // A failed transaction restores every field, including the completeness
    // record.  The index test against twice the true hR fails (quotient
    // 1/2) after it has checked generation and set the unit proof states.
    assert(reused.factor_base_generation_status() ==
           silex::ProofState::verified);
    {
        sflint::Arb wrong_hR;
        assert(silex::zeta_class_regulator_product(sflint::ArbRef(wrong_hR),
                                                   order, 128));
        ::arb_mul_2exp_si(wrong_hR.raw(), wrong_hR.raw(), 1);
        sflint::Fmpz aux_bound;
        assert(set_fmpz_si(aux_bound, 31));
        assert(!CertificationAccess::try_analytic_index_bound_with_units(
                reused, fresh_proven_units, sflint::ArbConstRef(wrong_hR),
                sflint::FmpzConstRef(aux_bound), 128, true));
    }
    assert_same_class_unit_provenance(reused, reused_units, fresh_grh,
                                      fresh_grh_units);

    // A relation appended after the grh acceptance.  (2) is the square of
    // the ramified prime above 2, and the accepted module already holds
    // it: the append is skipped as dependent and returns before the
    // metadata reset, so the accepted record stands.  (A reset happens only
    // for a retained row, and an accepted module has full rank and no
    // index to refine.)  This pins current behaviour; it is not a
    // revert-fail test.
    {
        const silex::FactorBase* base = reused.factor_base();
        assert(base != nullptr);
        silex::Relation relation(*base);
        silex::Element two(field);
        assert(two.set_si(2));
        assert(relation.set_generator(two));
        assert(reused.append_relation(relation));
    }
    assert_same_class_unit_provenance(reused, reused_units, fresh_grh,
                                      fresh_grh_units);
    return 0;
}

// A real-quadratic pair accepted against a GRH-conditional hR records
// completeness `grh` with basis `belabas_friedman` although the order has
// the unconditional L(1, chi) route: the record follows the route that
// produced the value.  The value is seeded into the validation cache, as
// when the L(1, chi) evaluation fails and the zeta route falls back to
// Belabas-Friedman (a seeded value is never unconditional).  Q(sqrt(10)),
// h = 2.
int test_real_quadratic_conditional_hr_records_belabas_friedman() {
    silex::NumberField field = quadratic_field(10);
    silex::Order equation = silex::test::equation_order(field);
    silex::Order order(field);
    assert(order.maximal_order(equation));
    assert(silex::detail::zeta_unconditional_route_available(order));
    sflint::Fmpz bound;
    assert(silex::factor_base_class_group_bound(sflint::FmpzRef(bound),
                                               order));
    silex::ClassGroupComputeOptions options;
    options.zeta_bf_max_cutoff = 20000;

    // An unlabelled candidate with generation checked to the required
    // bound, and proven units.
    silex::ClassGroupContext context;
    silex::ClassGroupCandidateOptions candidate_options;
    candidate_options.max_candidates = 5000;
    candidate_options.max_relations = 500;
    assert(context.compute_candidate(order, sflint::FmpzConstRef(bound),
                                     candidate_options));
    assert(context.has_presentation() || context.publish_presentation());
    sflint::Fmpz class_order;
    assert(context.order(sflint::FmpzRef(class_order)));
    assert(sflint::fmpz_equal_si(class_order, 2));
    sflint::Fmpz required_bound;
    assert(context.factor_base_generation_bound(
            sflint::FmpzRef(required_bound)));
    assert(context.check_factor_base_generation_bound(
            sflint::FmpzConstRef(required_bound)));

    silex::OrderUnitGroup units;
    assert(units.compute(order));
    silex::OrderUnitGroup scratch(order);
    silex::EmbeddingContext embeddings(field);
    options.requested_certification = silex::CertificationMode::grh;
    options.max_relations = 500;
    silex::detail::AnalyticClassRegulatorCache analytic_cache;
    sflint::Arb seeded;
    assert(silex::zeta_class_regulator_product(sflint::ArbRef(seeded), order,
                                               128));
    analytic_cache.seed(order, sflint::ArbConstRef(seeded), 128);
    assert(!analytic_cache.value_unconditional());
    silex::detail::ValidateRefineSummary summary;
    assert(silex::detail::try_validate_refine_loop(
            context, units, scratch, order, options, embeddings,
            analytic_cache, summary, 128, false));
    assert(summary.outcome == silex::detail::ValidateRefineOutcome::proven);
    // The completeness record is reported once the grh labels are
    // published.
    assert(CertificationAccess::publish_grh_labels(context, units, nullptr));
    assert(context.certification_status() == silex::CertificationMode::grh);
    assert(context.class_unit_completeness_certification() ==
           silex::CertificationMode::grh);
    assert(context.class_unit_completeness_basis() ==
           silex::ClassUnitCompletenessBasis::belabas_friedman);
    assert(context.analytic_class_regulator_certification() ==
           silex::CertificationMode::grh);
    return 0;
}

ulong relation_saturation_test_rank_mod(
        const std::vector<std::vector<ulong>>& columns,
        slong rows,
        ulong ell) {
    if (columns.empty()) {
        return 0;
    }
    nmod_mat_t matrix;
    nmod_mat_init(matrix, rows, static_cast<slong>(columns.size()), ell);
    for (std::size_t c = 0; c < columns.size(); ++c) {
        for (slong r = 0; r < rows; ++r) {
            nmod_mat_set_entry(matrix, r, static_cast<slong>(c),
                               columns[c][static_cast<std::size_t>(r)]);
        }
    }
    const slong rank = nmod_mat_rank(matrix);
    nmod_mat_clear(matrix);
    return static_cast<ulong>(rank);
}

// The ell-th-power character of a nonzero residue image; fails on zero.
bool relation_saturation_test_character(
        ulong& out,
        const silex::ResidueFieldElement& image,
        sflint::FmpzConstRef ell) {
    sflint::Fmpz log;
    if (image.is_zero() ||
        !image.quotient_log_mod_prime(sflint::FmpzRef(log), ell)) {
        return false;
    }
    out = fmpz_get_ui(log.raw());
    return true;
}

// Whether the last row k of the stack whose integral Gram-Schmidt data are
// `d` and `lambda` is size-reduced against the rows before it:
// |mu(k, j)| <= 1/2, that is 2 |lambda(k, j)| <= d_{j+1}, for all j < k.
bool relation_saturation_test_size_reduced(const sflint::FmpzMat& d,
                                           const sflint::FmpzMat& lambda,
                                           slong k) {
    for (slong j = 0; j < k; ++j) {
        sflint::Fmpz twice;
        fmpz_mul_2exp(twice.raw(),
                      sflint::fmpz_mat_entry(sflint::FmpzMatConstRef(lambda),
                                             k, j)
                              .raw(),
                      1);
        fmpz_abs(twice.raw(), twice.raw());
        if (fmpz_cmp(twice.raw(),
                     sflint::fmpz_mat_entry(sflint::FmpzMatConstRef(d), 0,
                                            j + 1)
                             .raw()) > 0) {
            return false;
        }
    }
    return true;
}

// Integral Gram-Schmidt data and size reduction (Cohen, GTM 138,
// Algorithm 2.6.7) on the basis b_0 = (3, 0), b_1 = (1, 3): d = (1, 9, 81),
// lambda(1, 0) = 3, and (10, 7) reduces to (10, 7) - 2 b_1 - 3 b_0 =
// (-1, 1), with mu = -1/3 and 1/3.
int test_relation_saturation_size_reduce_row() {
    sflint::FmpzMat basis(2, 2);
    sflint::fmpz_set_si(sflint::fmpz_mat_entry(sflint::FmpzMatRef(basis), 0, 0),
                        3);
    sflint::fmpz_set_si(sflint::fmpz_mat_entry(sflint::FmpzMatRef(basis), 1, 0),
                        1);
    sflint::fmpz_set_si(sflint::fmpz_mat_entry(sflint::FmpzMatRef(basis), 1, 1),
                        3);
    sflint::FmpzMat d(0, 0);
    sflint::FmpzMat lambda(0, 0);
    assert(silex::detail::integral_gram_schmidt(
            d, lambda, sflint::FmpzMatConstRef(basis)));
    assert(sflint::fmpz_mat_nrows(sflint::FmpzMatConstRef(d)) == 1 &&
           sflint::fmpz_mat_ncols(sflint::FmpzMatConstRef(d)) == 3);
    const slong expected_d[3] = {1, 9, 81};
    for (slong j = 0; j < 3; ++j) {
        assert(sflint::fmpz_equal_si(
                sflint::fmpz_mat_entry(sflint::FmpzMatConstRef(d), 0, j),
                expected_d[j]));
    }
    assert(sflint::fmpz_equal_si(
            sflint::fmpz_mat_entry(sflint::FmpzMatConstRef(lambda), 1, 0), 3));

    sflint::FmpzMat row(1, 2);
    sflint::fmpz_set_si(sflint::fmpz_mat_entry(sflint::FmpzMatRef(row), 0, 0),
                        10);
    sflint::fmpz_set_si(sflint::fmpz_mat_entry(sflint::FmpzMatRef(row), 0, 1),
                        7);
    assert(silex::detail::size_reduce_row_against_basis(
            sflint::FmpzMatRef(row), sflint::FmpzMatConstRef(basis),
            sflint::FmpzMatConstRef(d), sflint::FmpzMatConstRef(lambda)));
    assert(sflint::fmpz_equal_si(
            sflint::fmpz_mat_entry(sflint::FmpzMatConstRef(row), 0, 0), -1));
    assert(sflint::fmpz_equal_si(
            sflint::fmpz_mat_entry(sflint::FmpzMatConstRef(row), 0, 1), 1));

    // Dependent rows have no Gram-Schmidt data.
    sflint::fmpz_set_si(sflint::fmpz_mat_entry(sflint::FmpzMatRef(basis), 1, 0),
                        6);
    sflint::fmpz_set_si(sflint::fmpz_mat_entry(sflint::FmpzMatRef(basis), 1, 1),
                        0);
    assert(!silex::detail::integral_gram_schmidt(
            d, lambda, sflint::FmpzMatConstRef(basis)));
    return 0;
}

// Replaces `kernel`, the presentation's exact relation-kernel basis, by the
// basis relation_saturation_beta_coefficients size-reduces against, after
// checking it: it spans the same lattice, is LLL-reduced with FLINT's
// default parameters (fmpz_mat_is_reduced), and is cached.  For more than
// one row the default route depends on the generator count: above
// kSaturationKernelTransformMaxGenerators generators it comes from the
// certified extension route, which leaves the LLL-reduced basis read by
// relation_kernel_unit unbuilt.  When that route is not taken (at or below
// the crossover, or with SaturationKernelTestSeams force_transform_route)
// or fails, it
// comes, for entries of at most 250 bits, from FLINT's double-precision
// first phase when that phase is certified, which also leaves that basis
// unbuilt; `expect_first_phase` asserts that route.  Otherwise it is a copy
// of that LLL-reduced basis, which is then built.  When the extension
// route kept the basis from its row-subset attempt
// (kSaturationKernelSubsetExtraRows), the basis has fewer rows: they are
// relation-kernel vectors of full rank, LLL-reduced, spanning a sublattice
// of the kernel, and `kernel` is replaced by them all the same.
void relation_saturation_test_kernel_basis(
        sflint::FmpzMat& kernel,
        const silex::ClassGroupContext& context,
        bool expect_first_phase) {
    const slong rows = sflint::fmpz_mat_nrows(sflint::FmpzMatConstRef(kernel));
    const slong cols = sflint::fmpz_mat_ncols(sflint::FmpzMatConstRef(kernel));
    const slong raw_bits = ::fmpz_mat_max_bits(kernel.raw());
    const bool eligible = rows > 1 && raw_bits >= -250 && raw_bits <= 250;
    sflint::FmpzMat basis(0, 0);
    bool lll_basis_built = false;
    const slong subsets =
            silex::detail::TestHookAccess::saturation_kernel_subsets_kept();
    assert(silex::detail::relation_saturation_kernel_basis(
            basis, lll_basis_built, context));
    if (silex::detail::TestHookAccess::saturation_kernel_subsets_kept() !=
        subsets) {
        const slong subset_rows =
                sflint::fmpz_mat_nrows(sflint::FmpzMatConstRef(basis));
        assert(!expect_first_phase && !lll_basis_built);
        assert(subset_rows >= silex::detail::kSaturationKernelSubsetExtraRows &&
               subset_rows < rows &&
               sflint::fmpz_mat_ncols(sflint::FmpzMatConstRef(basis)) == cols);
        assert(::fmpz_mat_rank(basis.raw()) == subset_rows);
        // Each row is in the kernel: stacked on the kernel basis it adds
        // no rank.
        sflint::FmpzMat stack(rows + subset_rows, cols);
        for (slong r = 0; r < rows + subset_rows; ++r) {
            for (slong j = 0; j < cols; ++j) {
                sflint::fmpz_set(
                        sflint::fmpz_mat_entry(sflint::FmpzMatRef(stack), r,
                                               j),
                        r < rows ? sflint::fmpz_mat_entry(
                                           sflint::FmpzMatConstRef(kernel), r,
                                           j)
                                 : sflint::fmpz_mat_entry(
                                           sflint::FmpzMatConstRef(basis),
                                           r - rows, j));
            }
        }
        assert(::fmpz_mat_rank(stack.raw()) == rows);
        sflint::FmpzLll lll;
        assert(::fmpz_mat_is_reduced(basis.raw(), lll.raw()->delta,
                                     lll.raw()->eta));
        sflint::FmpzMat again(0, 0);
        bool built_again = true;
        assert(silex::detail::relation_saturation_kernel_basis(
                again, built_again, context));
        assert(::fmpz_mat_equal(again.raw(), basis.raw()) && !built_again);
        kernel = std::move(basis);
        return;
    }
    assert(eligible || rows > 1 || lll_basis_built);
    assert(!expect_first_phase || (eligible && !lll_basis_built));
    assert(sflint::fmpz_mat_nrows(sflint::FmpzMatConstRef(basis)) == rows &&
           sflint::fmpz_mat_ncols(sflint::FmpzMatConstRef(basis)) == cols);
    sflint::FmpzLll lll;
    assert(::fmpz_mat_is_reduced(basis.raw(), lll.raw()->delta,
                                 lll.raw()->eta));
    if (expect_first_phase) {
        // With FLINT's default routing a certified first phase is exactly
        // what fmpz_lll returns, so the basis equals it entry for entry.
        sflint::FmpzMat reference(rows, cols);
        ::fmpz_mat_set(reference.raw(), kernel.raw());
        ::fmpz_lll(reference.raw(), nullptr, lll.raw());
        assert(::fmpz_mat_equal(reference.raw(), basis.raw()));
    }
    sflint::FmpzMat basis_hnf(rows, cols);
    sflint::FmpzMat kernel_hnf(rows, cols);
    ::fmpz_mat_hnf(basis_hnf.raw(), basis.raw());
    ::fmpz_mat_hnf(kernel_hnf.raw(), kernel.raw());
    assert(::fmpz_mat_equal(basis_hnf.raw(), kernel_hnf.raw()));
    sflint::FmpzMat again(0, 0);
    bool built_again = false;
    assert(silex::detail::relation_saturation_kernel_basis(
            again, built_again, context));
    assert(::fmpz_mat_equal(again.raw(), basis.raw()));
    assert(built_again == lll_basis_built);
    kernel = std::move(basis);
}

// The saturation kernel basis from FLINT's certified first LLL phase.
// Q(sqrt(100000001)), x^2 - x - 25000000, in GRH mode on the LLL relation
// route (the real quadratic form route disabled), with the extension
// route skipped: the relation kernel has more than one row and entries of
// at most 250 bits, so the basis the beta rows are size-reduced against
// comes from fmpz_lll_d_with_removal_knapsack certified by the exact
// certificate (lat::detail::lll_certificate_holds), without building the
// LLL-reduced basis of relation_kernel_unit.  With
// proven units, each beta coefficient row differs from the presentation's
// row by a kernel vector and is size-reduced against that basis.
int test_relation_saturation_kernel_basis_first_phase() {
    using silex::detail::TestHookAccess;
    TestHookAccess::set_saturation_kernel_force_transform(true);
    TestHookAccess::set_real_quadratic_form_route_disabled(true);
    silex::NumberField field = shifted_quadratic_field(-1, -25000000);
    silex::Order equation_order = silex::test::equation_order(field);
    silex::Order maximal_order(field);
    assert(maximal_order.maximal_order(equation_order));
    sflint::Fmpz factor_base_bound;
    assert(silex::factor_base_class_group_bound(
            sflint::FmpzRef(factor_base_bound), maximal_order));

    silex::ClassGroupComputeOptions options;
    options.zeta_bf_max_cutoff = 20000;
    options.requested_certification = silex::CertificationMode::grh;
    silex::ClassGroupContext context;
    silex::OrderUnitGroup grh_units;
    assert(grh_units.compute_with_class_group(
            context, maximal_order, sflint::FmpzConstRef(factor_base_bound),
            options, 128));

    silex::FiniteAbelianGroup presentation;
    assert(context.presentation(presentation));
    const slong relation_count = context.relation_count();
    sflint::FmpzMat kernel(0, 0);
    {
        std::optional<sflint::FmpzMat> exact_kernel =
                presentation.relation_kernel_matrix();
        assert(exact_kernel.has_value());
        kernel = std::move(*exact_kernel);
    }
    const slong kernel_rows =
            sflint::fmpz_mat_nrows(sflint::FmpzMatConstRef(kernel));
    relation_saturation_test_kernel_basis(kernel, context, true);

    silex::OrderUnitGroup units(maximal_order);
    silex::EmbeddingContext embeddings(field);
    silex::ProofState unit_status = silex::ProofState::not_checked;
    bool units_changed = false;
    sflint::Fmpz unit_aux_bound;
    sflint::fmpz_set_si(sflint::FmpzRef(unit_aux_bound), 1000);
    assert(units.prove_index_bound(unit_status, units_changed, grh_units, 1,
                                   sflint::FmpzConstRef(unit_aux_bound), 2,
                                   embeddings, 128));
    assert(unit_status == silex::ProofState::verified);
    assert(units.certification_status() == silex::CertificationMode::proven);

    sflint::FmpzMat raw(context.invariant_count(), relation_count);
    assert(presentation.invariant_generator_relation_matrix(
            sflint::FmpzMatRef(raw)));
    sflint::Fmpz invariant;
    slong checked_rows = 0;
    for (slong i = 0; i < context.invariant_count(); ++i) {
        assert(context.invariant(sflint::FmpzRef(invariant), i));
        sflint::Fmpz ell;
        sflint::fmpz_set_si(sflint::FmpzRef(ell), 2);
        while (!sflint::fmpz_divisible(sflint::FmpzConstRef(invariant),
                                       sflint::FmpzConstRef(ell))) {
            fmpz_nextprime(ell.raw(), ell.raw(), 1);
        }
        sflint::FmpzMat coefficients(0, 0);
        assert(silex::detail::relation_saturation_beta_coefficients(
                coefficients, context, units, sflint::FmpzConstRef(ell)));
        // Row b of `coefficients` is invariant index beta_indices[b].
        std::vector<slong> beta_indices;
        for (slong k = 0; k < context.invariant_count(); ++k) {
            sflint::Fmpz value;
            assert(context.invariant(sflint::FmpzRef(value), k));
            if (sflint::fmpz_divisible(sflint::FmpzConstRef(value),
                                       sflint::FmpzConstRef(ell))) {
                beta_indices.push_back(k);
            }
        }
        const slong beta_count = static_cast<slong>(beta_indices.size());
        assert(sflint::fmpz_mat_nrows(sflint::FmpzMatConstRef(coefficients)) ==
               beta_count);
        for (slong b = 0; b < beta_count; ++b) {
            sflint::FmpzMat difference(kernel_rows + 1, relation_count);
            sflint::FmpzMat reduced_stack(kernel_rows + 1, relation_count);
            for (slong r = 0; r < kernel_rows; ++r) {
                for (slong j = 0; j < relation_count; ++j) {
                    fmpz_set(sflint::fmpz_mat_entry(
                                     sflint::FmpzMatRef(difference), r, j)
                                     .raw(),
                             sflint::fmpz_mat_entry(
                                     sflint::FmpzMatConstRef(kernel), r, j)
                                     .raw());
                    fmpz_set(sflint::fmpz_mat_entry(
                                     sflint::FmpzMatRef(reduced_stack), r, j)
                                     .raw(),
                             sflint::fmpz_mat_entry(
                                     sflint::FmpzMatConstRef(kernel), r, j)
                                     .raw());
                }
            }
            for (slong j = 0; j < relation_count; ++j) {
                const sflint::FmpzConstRef reduced_entry =
                        sflint::fmpz_mat_entry(
                                sflint::FmpzMatConstRef(coefficients), b, j);
                fmpz_set(sflint::fmpz_mat_entry(
                                 sflint::FmpzMatRef(reduced_stack),
                                 kernel_rows, j)
                                 .raw(),
                         reduced_entry.raw());
                fmpz_sub(sflint::fmpz_mat_entry(
                                 sflint::FmpzMatRef(difference),
                                 kernel_rows, j)
                                 .raw(),
                         sflint::fmpz_mat_entry(
                                 sflint::FmpzMatConstRef(raw),
                                 beta_indices[static_cast<std::size_t>(b)], j)
                                 .raw(),
                         reduced_entry.raw());
            }
            assert(fmpz_mat_rank(difference.raw()) == kernel_rows);
            sflint::FmpzMat d(0, 0);
            sflint::FmpzMat lambda(0, 0);
            assert(silex::detail::integral_gram_schmidt(
                    d, lambda, sflint::FmpzMatConstRef(reduced_stack)));
            assert(relation_saturation_test_size_reduced(d, lambda,
                                                         kernel_rows));
            ++checked_rows;
        }
    }
    assert(checked_rows > 0);
    // The size reduction left the LLL-reduced basis unbuilt.
    sflint::FmpzMat basis(0, 0);
    bool lll_basis_built = true;
    assert(silex::detail::relation_saturation_kernel_basis(
            basis, lll_basis_built, context));
    assert(!lll_basis_built);
    TestHookAccess::set_saturation_kernel_force_transform(false);
    TestHookAccess::set_real_quadratic_form_route_disabled(false);
    return 0;
}

// Checks `basis`, a relation-saturation kernel basis read back from
// `context`, against the presentation: it equals fmpz_lll of the exact
// relation-kernel basis entry for entry (so it spans the kernel), and the
// cached integral Gram-Schmidt data equal integral_gram_schmidt(basis).
void relation_saturation_test_kernel_basis_is_lll(
        const sflint::FmpzMat& basis,
        const silex::ClassGroupContext& context) {
    silex::FiniteAbelianGroup presentation;
    assert(context.presentation(presentation));
    std::optional<sflint::FmpzMat> kernel =
            presentation.relation_kernel_matrix();
    assert(kernel.has_value());
    const slong rows = sflint::fmpz_mat_nrows(sflint::FmpzMatConstRef(*kernel));
    assert(rows == context.relation_kernel_unit_count());
    sflint::FmpzLll lll;
    ::fmpz_lll(kernel->raw(), nullptr, lll.raw());
    assert(::fmpz_mat_equal(kernel->raw(), basis.raw()));

    sflint::FmpzMat d(0, 0);
    sflint::FmpzMat lambda(0, 0);
    assert(silex::detail::relation_saturation_kernel_gram(d, lambda, context));
    sflint::FmpzMat expected_d(0, 0);
    sflint::FmpzMat expected_lambda(0, 0);
    assert(silex::detail::integral_gram_schmidt(
            expected_d, expected_lambda, sflint::FmpzMatConstRef(basis)));
    assert(sflint::fmpz_mat_ncols(sflint::FmpzMatConstRef(d)) == rows + 1);
    assert(::fmpz_mat_equal(d.raw(), expected_d.raw()));
    assert(::fmpz_mat_equal(lambda.raw(), expected_lambda.raw()));
}

// Builds the relation-saturation kernel basis of `context` with `failure`
// injected into its first phase and checks the route: the phase ran and its
// result was used (none), or the injected failure replaced it once and the
// basis came from the fmpz_lll fallback, which builds the LLL-reduced basis
// of relation_kernel_unit.
sflint::FmpzMat relation_saturation_test_kernel_basis_with_failure(
        const silex::ClassGroupContext& context,
        silex::detail::CertifiedLllTestFailure failure) {
    using silex::detail::CertifiedLllTestFailure;
    using silex::detail::TestHookAccess;
    const slong injected = TestHookAccess::certified_lll_failures_injected();
    TestHookAccess::set_certified_lll_failure(failure);
    sflint::FmpzMat basis(0, 0);
    bool lll_basis_built = false;
    const bool built = silex::detail::relation_saturation_kernel_basis(
            basis, lll_basis_built, context);
    TestHookAccess::set_certified_lll_failure(
            CertifiedLllTestFailure::none);
    const bool injecting = failure != CertifiedLllTestFailure::none;
    assert(built);
    assert(lll_basis_built == injecting);
    assert(TestHookAccess::certified_lll_failures_injected() ==
           injected + (injecting ? 1 : 0));
    relation_saturation_test_kernel_basis_is_lll(basis, context);
    return basis;
}

// As above, for a failure injected into the extension route
// (SaturationKernelTestSeams).  The fallback reads the kernel from the left
// transform; on the small kernels used here FLINT's first phase is
// certified there, so the LLL-reduced basis of relation_kernel_unit stays
// unbuilt, and the basis is the one fmpz_lll returns.
sflint::FmpzMat relation_saturation_test_kernel_basis_with_failure(
        const silex::ClassGroupContext& context,
        silex::detail::SaturationKernelTestFailure failure) {
    using silex::detail::SaturationKernelTestFailure;
    using silex::detail::TestHookAccess;
    const slong injected = TestHookAccess::saturation_kernel_failures_injected();
    TestHookAccess::set_saturation_kernel_failure(failure);
    sflint::FmpzMat basis(0, 0);
    bool lll_basis_built = false;
    const bool built = silex::detail::relation_saturation_kernel_basis(
            basis, lll_basis_built, context);
    TestHookAccess::set_saturation_kernel_failure(
            SaturationKernelTestFailure::none);
    const bool injecting = failure != SaturationKernelTestFailure::none;
    assert(built);
    assert(!lll_basis_built);
    assert(TestHookAccess::saturation_kernel_failures_injected() ==
           injected + (injecting ? 1 : 0));
    relation_saturation_test_kernel_basis_is_lll(basis, context);
    return basis;
}

// Over Q with the factor base {2}, the relations 256, 16, 4, 2 have a
// relation kernel of rank 3 with small entries, so with the extension route
// skipped the first phase builds the saturation kernel basis.  When the
// phase reports failure or its
// result is not certified, the fallback builds the basis from fmpz_lll,
// equal to the basis the certified phase gives.  Publishing the
// presentation again resets the cached bases, so each case builds afresh.
int test_relation_saturation_kernel_basis_fallbacks() {
    using silex::detail::CertifiedLllTestFailure;
    using silex::detail::TestHookAccess;
    TestHookAccess::set_saturation_kernel_force_transform(true);
    silex::NumberField field = degree_one_field();
    silex::Order order;
    order = silex::test::equation_order(field);
    silex::ClassGroupContext context(order);
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 2));
    assert(context.build_factor_base(sflint::FmpzConstRef(bound)));
    const silex::FactorBase* base = context.factor_base();
    assert(base != nullptr);
    silex::Relation relation(*base);
    silex::Element alpha(field);
    for (const slong generator : {256, 16, 4, 2}) {
        assert(alpha.set_si(generator));
        assert(relation.set_generator(alpha));
        assert(context.append_relation(relation));
    }
    assert(context.relation_count() == 4);

    sflint::FmpzMat expected(0, 0);
    for (const CertifiedLllTestFailure failure :
         {CertifiedLllTestFailure::none,
          CertifiedLllTestFailure::first_phase,
          CertifiedLllTestFailure::certificate}) {
        assert(context.publish_presentation());
        assert(context.relation_kernel_unit_count() == 3);
        sflint::FmpzMat basis =
                relation_saturation_test_kernel_basis_with_failure(context,
                                                                   failure);
        if (failure == CertifiedLllTestFailure::none) {
            expected = std::move(basis);
        } else {
            assert(::fmpz_mat_equal(basis.raw(), expected.raw()));
        }
    }
    TestHookAccess::set_saturation_kernel_force_transform(false);
    return 0;
}

// The extension route of the saturation kernel basis, which every kernel of
// more than one row takes first above the size crossover
// (kSaturationKernelTransformMaxGenerators).  Over Q with the factor base
// {2}, the relations 256, 16, 4, 2 have a relation kernel of rank 3 with
// small entries over one generator, below the crossover, so by default the
// kernel is read from the left transform and no extension-route basis is
// kept.  With the route forced (force_extension_route) it reduces
// [c * relations | I] and keeps the checked kernel rows: the basis spans
// the exact kernel, is certified LLL-reduced, and leaves the LLL-reduced
// basis of relation_kernel_unit unbuilt.  When its row checks or its
// certificate fail, or when it is skipped (force_transform_route), the
// kernel is read from the left transform; when they fail only for the
// route's double-precision phase attempt, the route keeps fmpz_lll's rows.
// A kernel of one row (the relations 256, 16) never takes the route.
int test_relation_saturation_kernel_basis_extension_route() {
    using silex::detail::SaturationKernelTestFailure;
    using silex::detail::TestHookAccess;
    silex::NumberField field = degree_one_field();
    silex::Order order;
    order = silex::test::equation_order(field);
    silex::ClassGroupContext context(order);
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 2));
    assert(context.build_factor_base(sflint::FmpzConstRef(bound)));
    const silex::FactorBase* base = context.factor_base();
    assert(base != nullptr);
    silex::Relation relation(*base);
    silex::Element alpha(field);
    for (const slong generator : {256, 16, 4, 2}) {
        assert(alpha.set_si(generator));
        assert(relation.set_generator(alpha));
        assert(context.append_relation(relation));
    }

    assert(context.publish_presentation());
    assert(context.relation_kernel_unit_count() == 3);
    silex::FiniteAbelianGroup presentation;
    assert(context.presentation(presentation));
    std::optional<sflint::FmpzMat> kernel =
            presentation.relation_kernel_matrix();
    std::optional<sflint::FmpzMat> relations = presentation.relations();
    assert(kernel.has_value() && relations.has_value());
    const slong injected = TestHookAccess::saturation_kernel_failures_injected();
    slong kept = TestHookAccess::saturation_kernel_extensions_kept();
    sflint::FmpzMat basis(0, 0);
    bool lll_basis_built = true;

    // Below the crossover: the left transform and the certified first
    // phase, with no extension-route basis kept.
    assert(presentation.generator_count() <=
           silex::detail::kSaturationKernelTransformMaxGenerators);
    assert(silex::detail::relation_saturation_kernel_basis(
            basis, lll_basis_built, context));
    assert(!lll_basis_built);
    assert(TestHookAccess::saturation_kernel_extensions_kept() == kept);
    relation_saturation_test_kernel_basis_is_lll(basis, context);

    // Forced: the extension route.
    TestHookAccess::set_saturation_kernel_force_extension(true);
    assert(context.publish_presentation());
    lll_basis_built = true;
    assert(silex::detail::relation_saturation_kernel_basis(
            basis, lll_basis_built, context));
    assert(!lll_basis_built);
    assert(TestHookAccess::saturation_kernel_failures_injected() == injected);
    assert(TestHookAccess::saturation_kernel_extensions_kept() == kept + 1);
    kept = TestHookAccess::saturation_kernel_extensions_kept();
    assert(sflint::fmpz_mat_nrows(sflint::FmpzMatConstRef(basis)) == 3 &&
           sflint::fmpz_mat_ncols(sflint::FmpzMatConstRef(basis)) == 4);
    sflint::FmpzLll lll;
    assert(::fmpz_mat_is_reduced(basis.raw(), lll.raw()->delta,
                                 lll.raw()->eta));
    sflint::FmpzMat product(3, sflint::fmpz_mat_ncols(
                                       sflint::FmpzMatConstRef(*relations)));
    ::fmpz_mat_mul(product.raw(), basis.raw(), relations->raw());
    assert(::fmpz_mat_is_zero(product.raw()));
    sflint::FmpzMat basis_hnf(3, 4);
    sflint::FmpzMat kernel_hnf(3, 4);
    ::fmpz_mat_hnf(basis_hnf.raw(), basis.raw());
    ::fmpz_mat_hnf(kernel_hnf.raw(), kernel->raw());
    assert(::fmpz_mat_equal(basis_hnf.raw(), kernel_hnf.raw()));
    // The Gram data are those of the extension-route basis.
    sflint::FmpzMat d(0, 0);
    sflint::FmpzMat lambda(0, 0);
    sflint::FmpzMat expected_d(0, 0);
    sflint::FmpzMat expected_lambda(0, 0);
    assert(silex::detail::relation_saturation_kernel_gram(d, lambda, context));
    assert(silex::detail::integral_gram_schmidt(
            expected_d, expected_lambda, sflint::FmpzMatConstRef(basis)));
    assert(::fmpz_mat_equal(d.raw(), expected_d.raw()));
    assert(::fmpz_mat_equal(lambda.raw(), expected_lambda.raw()));

    for (const SaturationKernelTestFailure failure :
         {SaturationKernelTestFailure::first_phase,
          SaturationKernelTestFailure::certificate}) {
        assert(context.publish_presentation());
        relation_saturation_test_kernel_basis_with_failure(context, failure);
        assert(TestHookAccess::saturation_kernel_extensions_kept() == kept);
    }

    // A failure in the route's double-precision phase attempt only: the
    // route keeps fmpz_lll's rows, here the same basis as the phase's.
    for (const SaturationKernelTestFailure failure :
         {SaturationKernelTestFailure::phase_rows,
          SaturationKernelTestFailure::phase_certificate}) {
        assert(context.publish_presentation());
        const slong injected_before =
                TestHookAccess::saturation_kernel_failures_injected();
        TestHookAccess::set_saturation_kernel_failure(failure);
        sflint::FmpzMat fallback(0, 0);
        lll_basis_built = true;
        const bool built = silex::detail::relation_saturation_kernel_basis(
                fallback, lll_basis_built, context);
        TestHookAccess::set_saturation_kernel_failure(
                SaturationKernelTestFailure::none);
        assert(built && !lll_basis_built);
        assert(TestHookAccess::saturation_kernel_failures_injected() ==
               injected_before + 1);
        assert(TestHookAccess::saturation_kernel_extensions_kept() ==
               kept + 1);
        kept = TestHookAccess::saturation_kernel_extensions_kept();
        assert(::fmpz_mat_equal(fallback.raw(), basis.raw()));
    }

    // Skipped (force_transform_route overrides force_extension_route): the
    // basis comes from the left transform through the certified first
    // phase, which equals fmpz_lll of the exact kernel.
    TestHookAccess::set_saturation_kernel_force_transform(true);
    assert(context.publish_presentation());
    lll_basis_built = true;
    assert(silex::detail::relation_saturation_kernel_basis(
            basis, lll_basis_built, context));
    TestHookAccess::set_saturation_kernel_force_transform(false);
    assert(!lll_basis_built);
    assert(TestHookAccess::saturation_kernel_extensions_kept() == kept);
    relation_saturation_test_kernel_basis_is_lll(basis, context);
    TestHookAccess::set_saturation_kernel_force_extension(false);

    // One kernel row: the left transform, then fmpz_lll.
    silex::ClassGroupContext single(order);
    assert(single.build_factor_base(sflint::FmpzConstRef(bound)));
    const silex::FactorBase* single_base = single.factor_base();
    assert(single_base != nullptr);
    silex::Relation single_relation(*single_base);
    for (const slong generator : {256, 16}) {
        assert(alpha.set_si(generator));
        assert(single_relation.set_generator(alpha));
        assert(single.append_relation(single_relation));
    }
    assert(single.publish_presentation());
    assert(single.relation_kernel_unit_count() == 1);
    lll_basis_built = false;
    assert(silex::detail::relation_saturation_kernel_basis(
            basis, lll_basis_built, single));
    assert(lll_basis_built);
    assert(TestHookAccess::saturation_kernel_extensions_kept() == kept);
    relation_saturation_test_kernel_basis_is_lll(basis, single);
    return 0;
}

// The saturation kernel basis is a copy of the LLL-reduced basis of
// relation_kernel_unit when that is already built, and both bases and the
// Gram data are rebuilt for the new kernel after the presentation changes.
// Over Q with the factor base {2}: the relations 256, 16, 4 have a kernel
// of rank 2, and adding 2 gives one of rank 3.
int test_relation_saturation_kernel_basis_reuse_and_invalidation() {
    using silex::detail::CertifiedLllTestFailure;
    using silex::detail::TestHookAccess;
    silex::NumberField field = degree_one_field();
    silex::Order order;
    order = silex::test::equation_order(field);
    silex::ClassGroupContext context(order);
    sflint::Fmpz bound;
    assert(set_fmpz_si(bound, 2));
    assert(context.build_factor_base(sflint::FmpzConstRef(bound)));
    const silex::FactorBase* base = context.factor_base();
    assert(base != nullptr);
    silex::Relation relation(*base);
    silex::Element alpha(field);
    for (const slong generator : {256, 16, 4}) {
        assert(alpha.set_si(generator));
        assert(relation.set_generator(alpha));
        assert(context.append_relation(relation));
    }
    assert(context.publish_presentation());
    assert(context.relation_kernel_unit_count() == 2);

    // relation_kernel_unit builds the LLL-reduced basis first.  With every
    // first-phase run failing, the saturation basis is still built and no
    // failure is injected: the phase did not run, and the basis is the
    // copy of that LLL-reduced basis.
    silex::FactoredElement unit_witness(field);
    assert(context.relation_kernel_unit(unit_witness, 0));
    const slong injected = TestHookAccess::certified_lll_failures_injected();
    TestHookAccess::set_certified_lll_failure(
            CertifiedLllTestFailure::first_phase);
    sflint::FmpzMat basis(0, 0);
    bool lll_basis_built = false;
    const bool built = silex::detail::relation_saturation_kernel_basis(
            basis, lll_basis_built, context);
    TestHookAccess::set_certified_lll_failure(
            CertifiedLllTestFailure::none);
    assert(built && lll_basis_built);
    assert(TestHookAccess::certified_lll_failures_injected() == injected);
    assert(sflint::fmpz_mat_nrows(sflint::FmpzMatConstRef(basis)) == 2);
    relation_saturation_test_kernel_basis_is_lll(basis, context);

    // A new presentation resets both bases and the Gram data: with the
    // extension route skipped, the first phase builds the rank-3 basis, and
    // relation_kernel_unit's basis is left unbuilt.
    assert(alpha.set_si(2));
    assert(relation.set_generator(alpha));
    assert(context.append_relation(relation));
    assert(context.publish_presentation());
    assert(context.relation_kernel_unit_count() == 3);
    TestHookAccess::set_saturation_kernel_force_transform(true);
    basis = relation_saturation_test_kernel_basis_with_failure(
            context, CertifiedLllTestFailure::none);
    TestHookAccess::set_saturation_kernel_force_transform(false);
    assert(sflint::fmpz_mat_nrows(sflint::FmpzMatConstRef(basis)) == 3);
    return 0;
}

// Forcing the fallbacks of the certified first LLL phase, including the
// saturation kernel basis, leaves a proven computation unchanged.
// Q(sqrt(100000021)), x^2 - x - 25000005: the presentation is below the
// size crossover and the kernel entries are in the first phase's range, so
// by default the kernel is read from the left transform and goes to the
// certified first phase (see
// test_relation_saturation_kernel_basis_first_phase).  On the earlier
// fixture x^2 - x - 25000000 the kernel entries exceed that range since the
// factors of a quadratic defining polynomial modulo p come in canonical
// order.  With the first phase failing, or its certificate failing, on
// every run at every call site (CertifiedLllTestSeams), with the transform
// route forced, and with the extension route forced (certified, or with its
// checks or its certificate failing; SaturationKernelTestSeams),
// the proven class group, its saturation records with their proof records
// (rank, target rank and auxiliary-prime count) and the units are the
// same.
int test_relation_saturation_kernel_fallbacks_keep_proven_result() {
    using silex::detail::CertifiedLllTestFailure;
    using silex::detail::SaturationKernelTestFailure;
    using silex::detail::TestHookAccess;
    enum class Route { automatic, transform, extension };
    silex::NumberField field = shifted_quadratic_field(-1, -25000005);
    silex::Order equation_order = silex::test::equation_order(field);
    silex::Order maximal_order(field);
    assert(maximal_order.maximal_order(equation_order));
    sflint::Fmpz factor_base_bound;
    assert(silex::factor_base_class_group_bound(
            sflint::FmpzRef(factor_base_bound), maximal_order));

    struct ProvenResult {
        std::vector<sflint::Fmpz> invariants;
        std::vector<sflint::Fmpz> saturation_ells;
        std::vector<silex::ProofState> saturation_states;
        std::vector<slong> saturation_ranks;
        std::vector<slong> saturation_target_ranks;
        std::vector<slong> saturation_local_primes;
        sflint::Arb regulator;
    };
    auto compute = [&](CertifiedLllTestFailure failure,
                       SaturationKernelTestFailure extension_failure,
                       Route route) {
        silex::ClassGroupComputeOptions options;
        options.zeta_bf_max_cutoff = 20000;
        options.requested_certification = silex::CertificationMode::proven;
        silex::ClassGroupContext context;
        silex::OrderUnitGroup units;
        const slong injected =
                TestHookAccess::certified_lll_failures_injected() +
                TestHookAccess::saturation_kernel_failures_injected();
        const slong extensions_kept =
                TestHookAccess::saturation_kernel_extensions_kept();
        TestHookAccess::set_certified_lll_failure(failure);
        TestHookAccess::set_saturation_kernel_failure(extension_failure);
        const slong beta_solved = TestHookAccess::saturation_beta_rows_solved();
        const slong subsets_kept =
                TestHookAccess::saturation_kernel_subsets_kept();
        TestHookAccess::set_saturation_kernel_force_transform(
                route == Route::transform);
        TestHookAccess::set_saturation_kernel_force_extension(
                route == Route::extension);
        const bool computed = units.compute_with_class_group(
                context, maximal_order,
                sflint::FmpzConstRef(factor_base_bound), options, 128);
        TestHookAccess::set_certified_lll_failure(
                CertifiedLllTestFailure::none);
        TestHookAccess::set_saturation_kernel_failure(
                SaturationKernelTestFailure::none);
        TestHookAccess::set_saturation_kernel_force_transform(false);
        TestHookAccess::set_saturation_kernel_force_extension(false);
        assert(computed);
        const slong injections =
                TestHookAccess::certified_lll_failures_injected() +
                TestHookAccess::saturation_kernel_failures_injected() -
                injected;
        assert(failure == CertifiedLllTestFailure::none &&
                       extension_failure == SaturationKernelTestFailure::none
                       ? injections == 0
                       : injections > 0);
        // This presentation is below the size crossover, so on the default
        // route the multi-row kernel is read from the left transform, as
        // when the transform route is forced.  With the extension route
        // forced the kernel takes it, keeps its basis, and the beta rows
        // are solved from its image rows; failing the extension route
        // makes neither happen.
        silex::FiniteAbelianGroup presentation;
        assert(context.presentation(presentation));
        assert(presentation.generator_count() <=
               silex::detail::kSaturationKernelTransformMaxGenerators);
        const slong extensions =
                TestHookAccess::saturation_kernel_extensions_kept() -
                extensions_kept;
        const slong solved =
                TestHookAccess::saturation_beta_rows_solved() - beta_solved;
        // A failed index check of the row-subset attempt
        // (subset_index) only sends the route to all the rows, so the
        // route still keeps its basis, and no subset basis is kept.
        const bool route_failure =
                extension_failure != SaturationKernelTestFailure::none &&
                extension_failure != SaturationKernelTestFailure::subset_index;
        const bool extension_expected =
                route == Route::extension &&
                failure == CertifiedLllTestFailure::none && !route_failure;
        if (extension_expected) {
            assert(extensions > 0 && solved > 0);
        } else if (route != Route::extension || route_failure) {
            assert(extensions == 0 && solved == 0);
        }
        if (extension_failure == SaturationKernelTestFailure::subset_index) {
            assert(TestHookAccess::saturation_kernel_subsets_kept() ==
                   subsets_kept);
        }
        assert_proven_class_group_certification(context);
        assert(units.certification_status() ==
               silex::CertificationMode::proven);

        ProvenResult result;
        for (slong i = 0; i < context.invariant_count(); ++i) {
            result.invariants.emplace_back();
            assert(context.invariant(
                    sflint::FmpzRef(result.invariants.back()), i));
        }
        assert(context.relation_saturation_record_count() > 0);
        for (slong i = 0; i < context.relation_saturation_record_count();
             ++i) {
            result.saturation_ells.emplace_back();
            silex::ProofState state = silex::ProofState::not_checked;
            assert(context.relation_saturation_record(
                    sflint::FmpzRef(result.saturation_ells.back()), state,
                    i));
            result.saturation_states.push_back(state);
            silex::ProofState proof_status = silex::ProofState::not_checked;
            slong rank = -1;
            slong target_rank = -1;
            slong local_primes = -1;
            assert(CertificationAccess::relation_saturation_proof_record(
                    context,
                    sflint::FmpzConstRef(result.saturation_ells.back()),
                    proof_status, rank, target_rank, local_primes));
            assert(proof_status == state);
            result.saturation_ranks.push_back(rank);
            result.saturation_target_ranks.push_back(target_rank);
            result.saturation_local_primes.push_back(local_primes);
        }
        assert(units.regulator(sflint::ArbRef(result.regulator)));
        return result;
    };

    const ProvenResult expected =
            compute(CertifiedLllTestFailure::none,
                    SaturationKernelTestFailure::none, Route::automatic);
    assert(!expected.invariants.empty());
    struct Case {
        CertifiedLllTestFailure failure;
        SaturationKernelTestFailure extension_failure;
        Route route;
    };
    const Case cases[] = {
            {CertifiedLllTestFailure::first_phase,
             SaturationKernelTestFailure::none, Route::automatic},
            {CertifiedLllTestFailure::certificate,
             SaturationKernelTestFailure::none, Route::automatic},
            {CertifiedLllTestFailure::first_phase,
             SaturationKernelTestFailure::none, Route::extension},
            {CertifiedLllTestFailure::certificate,
             SaturationKernelTestFailure::none, Route::extension},
            {CertifiedLllTestFailure::none,
             SaturationKernelTestFailure::none, Route::transform},
            {CertifiedLllTestFailure::none,
             SaturationKernelTestFailure::none, Route::extension},
            {CertifiedLllTestFailure::none,
             SaturationKernelTestFailure::first_phase, Route::extension},
            {CertifiedLllTestFailure::none,
             SaturationKernelTestFailure::certificate, Route::extension},
            {CertifiedLllTestFailure::none,
             SaturationKernelTestFailure::subset_index, Route::extension},
    };
    for (const Case& c : cases) {
        const ProvenResult result =
                compute(c.failure, c.extension_failure, c.route);
        assert(result.invariants.size() == expected.invariants.size());
        for (std::size_t i = 0; i < expected.invariants.size(); ++i) {
            assert(sflint::fmpz_equal(
                    sflint::FmpzConstRef(result.invariants[i]),
                    sflint::FmpzConstRef(expected.invariants[i])));
        }
        assert(result.saturation_ells.size() ==
               expected.saturation_ells.size());
        for (std::size_t i = 0; i < expected.saturation_ells.size(); ++i) {
            assert(sflint::fmpz_equal(
                    sflint::FmpzConstRef(result.saturation_ells[i]),
                    sflint::FmpzConstRef(expected.saturation_ells[i])));
            assert(result.saturation_states[i] ==
                   expected.saturation_states[i]);
            assert(result.saturation_ranks[i] == expected.saturation_ranks[i]);
            assert(result.saturation_target_ranks[i] ==
                   expected.saturation_target_ranks[i]);
            assert(result.saturation_local_primes[i] ==
                   expected.saturation_local_primes[i]);
        }
        assert(::arb_equal(result.regulator.raw(),
                           expected.regulator.raw()));
    }
    return 0;
}

// The row-subset attempt of the saturation kernel's extension route
// (kSaturationKernelSubsetExtraRows) runs only on the extension-first
// route, above the size crossover kSaturationKernelTransformMaxGenerators,
// where the beta rows are solved from its image rows.  Both fields are
// computed `proven` with the default routes.
//
// Below the crossover: Q(sqrt(100000001)), x^2 - x - 25000000, h = 720,
// 23 generators.  Its kernel entries exceed the 250 bits of the certified
// first phase, so the kernel basis comes from the extension route without
// its image rows, and the beta rows are read from the left transform.  The
// route reduces all the rows: the basis has one row per relation-kernel
// unit and no subset basis is kept.  (A subset basis there would leave the
// left transform's coordinates outside the subset unreduced, and the beta
// rows would fail to build.)
//
// Above it: Q(sqrt(100000005)), x^2 - x - 25000001, h = 212, more than
// 32 generators: the subset attempt keeps its basis.
int test_relation_saturation_subset_attempt_crossover() {
    using silex::detail::TestHookAccess;
    struct Case {
        slong c0;
        slong class_order;
        bool above;
    };
    const Case cases[] = {{-25000000, 720, false}, {-25000001, 212, true}};
    for (const Case& c : cases) {
        silex::NumberField field = shifted_quadratic_field(-1, c.c0);
        silex::Order equation_order = silex::test::equation_order(field);
        silex::Order maximal_order(field);
        assert(maximal_order.maximal_order(equation_order));
        sflint::Fmpz factor_base_bound;
        assert(silex::factor_base_class_group_bound(
                sflint::FmpzRef(factor_base_bound), maximal_order));
        silex::ClassGroupComputeOptions options;
        options.zeta_bf_max_cutoff = 20000;
        options.requested_certification = silex::CertificationMode::proven;
        silex::ClassGroupContext context;
        silex::OrderUnitGroup units;
        const slong extensions =
                TestHookAccess::saturation_kernel_extensions_kept();
        const slong subsets = TestHookAccess::saturation_kernel_subsets_kept();
        assert(units.compute_with_class_group(
                context, maximal_order,
                sflint::FmpzConstRef(factor_base_bound), options, 128));
        assert_proven_class_group_certification(context);
        assert(units.certification_status() ==
               silex::CertificationMode::proven);
        sflint::Fmpz value;
        assert(context.order(sflint::FmpzRef(value)));
        assert(sflint::fmpz_equal_si(value, c.class_order));
        silex::FiniteAbelianGroup presentation;
        assert(context.presentation(presentation));
        assert((presentation.generator_count() >
                silex::detail::kSaturationKernelTransformMaxGenerators) ==
               c.above);
        assert(TestHookAccess::saturation_kernel_extensions_kept() >
               extensions);
        const slong subsets_kept =
                TestHookAccess::saturation_kernel_subsets_kept() - subsets;
        sflint::FmpzMat basis(0, 0);
        bool lll_basis_built = true;
        assert(silex::detail::relation_saturation_kernel_basis(
                basis, lll_basis_built, context));
        const slong kernel_rows = context.relation_kernel_unit_count();
        if (c.above) {
            assert(subsets_kept > 0);
            assert(::fmpz_mat_nrows(basis.raw()) < kernel_rows);
        } else {
            assert(subsets_kept == 0);
            assert(::fmpz_mat_nrows(basis.raw()) == kernel_rows);
        }
    }
    return 0;
}

// Both call orders of relation_kernel_unit and the relation-saturation
// proof on a presentation above the size crossover
// (kSaturationKernelTransformMaxGenerators).  Q(sqrt(100000005)),
// x^2 - x - 25000001, h = 212 = 2^2 * 53, computed `proven`.  Publishing
// the same relations again drops the cached kernel bases, so each order
// starts from none.  With the saturation proof first, the kernel basis its
// beta rows are size-reduced against comes from the extension route's
// row-subset attempt (kSaturationKernelSubsetExtraRows) and the
// LLL-reduced basis of relation_kernel_unit stays unbuilt; with
// relation_kernel_unit first, that LLL-reduced basis is built and the
// saturation basis is a copy of it.  The two bases are LLL-reduced, the
// first spans a sublattice of the kernel lattice the second spans,
// relation_kernel_unit returns the same units
// in both orders, and the proofs at ell = 2 and 53 verify in both with the
// same rank and target rank.  Only the auxiliary primes the proofs use may
// differ (the documented call-order dependence of the saturation proof
// records); the test does not fix them.
int test_relation_saturation_call_orders_above_crossover() {
    using silex::detail::TestHookAccess;
    silex::NumberField field = shifted_quadratic_field(-1, -25000001);
    silex::Order equation_order = silex::test::equation_order(field);
    silex::Order maximal_order(field);
    assert(maximal_order.maximal_order(equation_order));
    sflint::Fmpz factor_base_bound;
    assert(silex::factor_base_class_group_bound(
            sflint::FmpzRef(factor_base_bound), maximal_order));
    silex::ClassGroupComputeOptions options;
    options.zeta_bf_max_cutoff = 20000;
    options.requested_certification = silex::CertificationMode::proven;
    silex::ClassGroupContext context;
    silex::OrderUnitGroup units;
    assert(units.compute_with_class_group(
            context, maximal_order, sflint::FmpzConstRef(factor_base_bound),
            options, 128));
    assert_proven_class_group_certification(context);
    assert(units.certification_status() == silex::CertificationMode::proven);
    sflint::Fmpz value;
    assert(context.order(sflint::FmpzRef(value)));
    assert(sflint::fmpz_equal_si(value, 212));

    silex::FiniteAbelianGroup presentation;
    assert(context.presentation(presentation));
    assert(presentation.generator_count() >
           silex::detail::kSaturationKernelTransformMaxGenerators);
    const slong relation_count = context.relation_count();
    const slong kernel_rows = context.relation_kernel_unit_count();
    assert(kernel_rows > 1);
    sflint::FmpzMat raw(context.invariant_count(), relation_count);
    assert(presentation.invariant_generator_relation_matrix(
            sflint::FmpzMatRef(raw)));

    // The ell-local proof reads dlog columns only at degree-one primes
    // above p = 1 mod ell.  For ell = 53 (target rank 2: one beta row and
    // the fundamental unit) these are p = 107, 743, 1061, ...  Here 743 is
    // inert and the two columns at the primes above 107 do not reach rank
    // 2, so the bound must include 1061 (bounds 127 and 1000 leave the
    // ell = 53 record unavailable).
    sflint::Fmpz aux_bound;
    sflint::fmpz_set_si(sflint::FmpzRef(aux_bound), 1100);
    const slong ells[] = {2, 53};
    struct OrderResult {
        sflint::FmpzMat basis{0, 0};
        std::vector<silex::FactoredElement> kernel_units;
        slong ranks[2] = {-1, -1};
        slong target_ranks[2] = {-1, -1};
        slong local_primes[2] = {-1, -1};
    };
    auto republish = [&]() {
        assert(context.publish_presentation());
        silex::FiniteAbelianGroup again;
        assert(context.presentation(again));
        sflint::FmpzMat again_raw(context.invariant_count(), relation_count);
        assert(again.invariant_generator_relation_matrix(
                sflint::FmpzMatRef(again_raw)));
        assert(::fmpz_mat_equal(again_raw.raw(), raw.raw()));
        assert(context.relation_kernel_unit_count() == kernel_rows);
    };
    auto read_kernel_units = [&](OrderResult& result) {
        for (slong i = 0; i < kernel_rows; ++i) {
            result.kernel_units.emplace_back(field);
            assert(context.relation_kernel_unit(result.kernel_units.back(),
                                                i));
        }
    };
    auto prove = [&](OrderResult& result) {
        for (int e = 0; e < 2; ++e) {
            sflint::Fmpz ell;
            sflint::fmpz_set_si(sflint::FmpzRef(ell), ells[e]);
            assert(context.try_prove_relation_saturation_with_units(
                    units, sflint::FmpzConstRef(ell),
                    sflint::FmpzConstRef(aux_bound)));
            silex::ProofState status = silex::ProofState::not_checked;
            assert(CertificationAccess::relation_saturation_proof_record(
                    context, sflint::FmpzConstRef(ell), status,
                    result.ranks[e], result.target_ranks[e],
                    result.local_primes[e]));
            assert(status == silex::ProofState::verified);
            assert(result.local_primes[e] > 0);
        }
    };

    // Saturation first: the extension route builds the saturation basis,
    // and relation_kernel_unit's basis stays unbuilt until it is called.
    OrderResult saturation_first;
    republish();
    {
        const slong kept = TestHookAccess::saturation_kernel_extensions_kept();
        const slong subsets = TestHookAccess::saturation_kernel_subsets_kept();
        bool lll_basis_built = true;
        assert(silex::detail::relation_saturation_kernel_basis(
                saturation_first.basis, lll_basis_built, context));
        assert(!lll_basis_built);
        assert(TestHookAccess::saturation_kernel_extensions_kept() ==
               kept + 1);
        assert(TestHookAccess::saturation_kernel_subsets_kept() ==
               subsets + 1);
        prove(saturation_first);
        assert(TestHookAccess::saturation_kernel_extensions_kept() ==
               kept + 1);
        read_kernel_units(saturation_first);
    }

    // relation_kernel_unit first: the saturation basis is a copy of its
    // LLL-reduced basis, and the extension route does not run.
    OrderResult kernel_unit_first;
    republish();
    {
        read_kernel_units(kernel_unit_first);
        const slong kept = TestHookAccess::saturation_kernel_extensions_kept();
        bool lll_basis_built = false;
        assert(silex::detail::relation_saturation_kernel_basis(
                kernel_unit_first.basis, lll_basis_built, context));
        assert(lll_basis_built);
        prove(kernel_unit_first);
        assert(TestHookAccess::saturation_kernel_extensions_kept() == kept);
    }

    // Both bases are LLL-reduced; the second is a basis of the kernel and
    // the first spans a sublattice of it.
    sflint::FmpzLll lll;
    const slong subset_rows =
            ::fmpz_mat_nrows(saturation_first.basis.raw());
    assert(subset_rows >= silex::detail::kSaturationKernelSubsetExtraRows &&
           subset_rows < kernel_rows &&
           ::fmpz_mat_ncols(saturation_first.basis.raw()) == relation_count);
    assert(::fmpz_mat_rank(saturation_first.basis.raw()) == subset_rows);
    assert(::fmpz_mat_nrows(kernel_unit_first.basis.raw()) == kernel_rows &&
           ::fmpz_mat_ncols(kernel_unit_first.basis.raw()) == relation_count);
    for (const OrderResult* result : {&saturation_first, &kernel_unit_first}) {
        assert(::fmpz_mat_is_reduced(result->basis.raw(), lll.raw()->delta,
                                     lll.raw()->eta));
    }
    sflint::FmpzMat stacked(kernel_rows + subset_rows, relation_count);
    for (slong r = 0; r < kernel_rows + subset_rows; ++r) {
        for (slong j = 0; j < relation_count; ++j) {
            sflint::fmpz_set(
                    sflint::fmpz_mat_entry(sflint::FmpzMatRef(stacked), r, j),
                    r < kernel_rows
                            ? sflint::fmpz_mat_entry(
                                      sflint::FmpzMatConstRef(
                                              kernel_unit_first.basis),
                                      r, j)
                            : sflint::fmpz_mat_entry(
                                      sflint::FmpzMatConstRef(
                                              saturation_first.basis),
                                      r - kernel_rows, j));
        }
    }
    sflint::FmpzMat stacked_hnf(kernel_rows + subset_rows, relation_count);
    sflint::FmpzMat second_hnf(kernel_rows, relation_count);
    ::fmpz_mat_hnf(stacked_hnf.raw(), stacked.raw());
    ::fmpz_mat_hnf(second_hnf.raw(), kernel_unit_first.basis.raw());
    // The stack's HNF is the kernel's HNF followed by zero rows.
    const sflint::Fmpz zero;
    for (slong r = 0; r < kernel_rows + subset_rows; ++r) {
        for (slong j = 0; j < relation_count; ++j) {
            assert(sflint::fmpz_equal(
                    sflint::fmpz_mat_entry(sflint::FmpzMatConstRef(stacked_hnf),
                                           r, j),
                    r < kernel_rows
                            ? sflint::fmpz_mat_entry(
                                      sflint::FmpzMatConstRef(second_hnf), r,
                                      j)
                            : sflint::FmpzConstRef(zero)));
        }
    }

    // relation_kernel_unit does not depend on the order.
    for (std::size_t i = 0; i < static_cast<std::size_t>(kernel_rows); ++i) {
        const silex::FactoredElement& left = saturation_first.kernel_units[i];
        const silex::FactoredElement& right =
                kernel_unit_first.kernel_units[i];
        assert(left.length() == right.length());
        for (slong f = 0; f < left.length(); ++f) {
            slong left_exponent = 0;
            slong right_exponent = 0;
            assert(left.exponent(left_exponent, f));
            assert(right.exponent(right_exponent, f));
            assert(left_exponent == right_exponent);
            assert(left.factor(f) != nullptr && right.factor(f) != nullptr);
            assert(left.factor(f)->equal(*right.factor(f)));
        }
    }

    // The proofs agree in rank and target rank.
    for (int e = 0; e < 2; ++e) {
        assert(saturation_first.ranks[e] == kernel_unit_first.ranks[e]);
        assert(saturation_first.target_ranks[e] ==
               kernel_unit_first.target_ranks[e]);
    }
    return 0;
}

// The relation-saturation beta rows are size-reduced against an
// LLL-reduced basis of relation-kernel vectors.  Q(sqrt(100000005)),
// x^2 - x - 25000001: h = 212 with invariants [106, 2], w = 2, unit rank 1,
// regulator 18.19753721763815524762... (certified independently).  Each
// reduced coefficient row differs from the presentation's row for
// g_i^{d_i} by a relation-kernel vector and is size-reduced against that
// basis, here from the row-subset attempt of the extension route (a
// sublattice of the kernel); the raw rows of this presentation are not.  A reduced
// beta_i therefore differs from the raw one by a unit, so at the same
// auxiliary primes the raw and reduced ell-th-power characters give the
// same rank modulo ell: for ell = 2 with the torsion row and for ell = 53
// without it (-1 is a 53rd power).  The raw characters are the linear
// combinations of the relation-generator characters.  The row-subset
// attempt needs more than kSaturationKernelSubsetExtraRows kernel rows,
// which this presentation has only with the relations its grh initial
// search keeps without the torsion-redundant pair test; the test is turned
// off while the presentation is built.
int test_relation_saturation_beta_rows_size_reduced() {
    silex::NumberField field = shifted_quadratic_field(-1, -25000001);
    silex::Order equation_order = silex::test::equation_order(field);
    silex::Order maximal_order(field);
    assert(maximal_order.maximal_order(equation_order));
    sflint::Fmpz factor_base_bound;
    assert(silex::factor_base_class_group_bound(
            sflint::FmpzRef(factor_base_bound), maximal_order));

    silex::ClassGroupComputeOptions options;
    options.zeta_bf_max_cutoff = 20000;
    options.requested_certification = silex::CertificationMode::grh;
    silex::ClassGroupContext context;
    silex::OrderUnitGroup grh_units;
    silex::detail::TestHookAccess::set_initial_pair_relation_test_disabled(
            true);
    const bool computed = grh_units.compute_with_class_group(
            context, maximal_order, sflint::FmpzConstRef(factor_base_bound),
            options, 128);
    silex::detail::TestHookAccess::set_initial_pair_relation_test_disabled(
            false);
    assert(computed);
    sflint::Fmpz value;
    assert(context.order(sflint::FmpzRef(value)));
    assert(sflint::fmpz_equal_si(value, 212));

    silex::OrderUnitGroup units(maximal_order);
    silex::EmbeddingContext embeddings(field);
    silex::ProofState unit_status = silex::ProofState::not_checked;
    bool units_changed = false;
    sflint::Fmpz unit_aux_bound;
    sflint::fmpz_set_si(sflint::FmpzRef(unit_aux_bound), 1000);
    assert(units.prove_index_bound(unit_status, units_changed, grh_units, 1,
                                   sflint::FmpzConstRef(unit_aux_bound), 2,
                                   embeddings, 128));
    assert(unit_status == silex::ProofState::verified);
    assert(units.certification_status() == silex::CertificationMode::proven);
    assert(units.free_rank() == 1);
    silex::FactoredElement fundamental_unit(field);
    assert(units.free_generator(fundamental_unit, 0));
    silex::OrderElement torsion(maximal_order);
    assert(units.torsion_generator(torsion));

    silex::FiniteAbelianGroup presentation;
    assert(context.presentation(presentation));
    const slong relation_count = context.relation_count();
    sflint::FmpzMat raw(context.invariant_count(), relation_count);
    assert(presentation.invariant_generator_relation_matrix(
            sflint::FmpzMatRef(raw)));
    sflint::FmpzMat kernel(0, 0);
    {
        std::optional<sflint::FmpzMat> exact_kernel =
                presentation.relation_kernel_matrix();
        assert(exact_kernel.has_value());
        kernel = std::move(*exact_kernel);
    }
    const slong exact_rows =
            sflint::fmpz_mat_nrows(sflint::FmpzMatConstRef(kernel));
    assert(exact_rows > 1);
    sflint::FmpzMat exact(exact_rows, relation_count);
    sflint::fmpz_mat_set(sflint::FmpzMatRef(exact),
                         sflint::FmpzMatConstRef(kernel));
    // Size reduction below is checked against the basis the beta rows use.
    // The presentation is above the size crossover with more than
    // 1 + kSaturationKernelSubsetExtraRows relations over its rank, so that
    // basis came from the extension route's row-subset attempt: relation-
    // kernel vectors spanning a sublattice of the kernel.
    const slong subsets =
            silex::detail::TestHookAccess::saturation_kernel_subsets_kept();
    relation_saturation_test_kernel_basis(kernel, context, false);
    assert(silex::detail::TestHookAccess::saturation_kernel_subsets_kept() ==
           subsets + 1);
    const slong kernel_rows =
            sflint::fmpz_mat_nrows(sflint::FmpzMatConstRef(kernel));
    assert(kernel_rows < exact_rows);
    bool raw_size_reduced = true;

    std::vector<silex::Element> generators;
    generators.reserve(static_cast<std::size_t>(relation_count));
    for (slong j = 0; j < relation_count; ++j) {
        generators.emplace_back(field);
        assert(context.relation_generator(generators.back(), j));
    }

    for (const slong ell_value : {2, 53}) {
        sflint::Fmpz ell;
        sflint::fmpz_set_si(sflint::FmpzRef(ell), ell_value);
        const ulong ell_ui = static_cast<ulong>(ell_value);

        std::vector<silex::FactoredElement> reduced;
        assert(silex::detail::relation_saturation_beta_rows(
                reduced, context, units, sflint::FmpzConstRef(ell)));
        {
            // Units that are not proven are refused.
            std::vector<silex::FactoredElement> refused;
            assert(!silex::detail::relation_saturation_beta_rows(
                    refused, context, grh_units, sflint::FmpzConstRef(ell)));
        }
        std::vector<slong> beta_indices;
        for (slong i = 0; i < context.invariant_count(); ++i) {
            assert(context.invariant(sflint::FmpzRef(value), i));
            if (sflint::fmpz_divisible(sflint::FmpzConstRef(value),
                                       sflint::FmpzConstRef(ell))) {
                beta_indices.push_back(i);
            }
        }
        const slong beta_count = static_cast<slong>(beta_indices.size());
        assert(beta_count > 0 && beta_count == static_cast<slong>(reduced.size()));

        // Each reduced coefficient row differs from the raw row of
        // g_i^{d_i} by a relation-kernel vector (the integer kernel is
        // saturated, so membership in its rational span suffices) and is
        // size-reduced against that kernel basis: |mu(row, l)| <= 1/2.
        sflint::FmpzMat coefficients(0, 0);
        const slong solved_before =
                silex::detail::TestHookAccess::saturation_beta_rows_solved();
        assert(silex::detail::relation_saturation_beta_coefficients(
                coefficients, context, units, sflint::FmpzConstRef(ell)));
        // The presentation is above the size crossover, so the kernel basis
        // came from the extension route by default and the rows were solved
        // from its image rows.
        assert(presentation.generator_count() >
               silex::detail::kSaturationKernelTransformMaxGenerators);
        assert(silex::detail::TestHookAccess::saturation_beta_rows_solved() ==
               solved_before + 1);
        {
            // With the solve failing, the rows are read from the left
            // transform instead.  The kernel basis here comes from the
            // row-subset attempt, a basis of the kernel of A_S only, so two
            // representatives of the same coset of the relation kernel need
            // not reduce to the same vector; only their difference is
            // checked.
            silex::detail::TestHookAccess::set_saturation_kernel_failure(
                    silex::detail::SaturationKernelTestFailure::beta_solve);
            sflint::FmpzMat transform_rows(0, 0);
            const bool ok =
                    silex::detail::relation_saturation_beta_coefficients(
                            transform_rows, context, units,
                            sflint::FmpzConstRef(ell));
            silex::detail::TestHookAccess::set_saturation_kernel_failure(
                    silex::detail::SaturationKernelTestFailure::none);
            assert(ok);
            assert(silex::detail::TestHookAccess::saturation_beta_rows_solved() ==
                   solved_before + 1);
            // The two readings differ by a relation-kernel vector (rows
            // at a tie |mu| = 1/2 of the size reduction may differ).
            assert(sflint::fmpz_mat_nrows(
                           sflint::FmpzMatConstRef(transform_rows)) ==
                   sflint::fmpz_mat_nrows(
                           sflint::FmpzMatConstRef(coefficients)));
            for (slong b = 0; b < sflint::fmpz_mat_nrows(
                                          sflint::FmpzMatConstRef(coefficients));
                 ++b) {
                sflint::FmpzMat stack(exact_rows + 1, relation_count);
                for (slong j = 0; j < relation_count; ++j) {
                    for (slong r = 0; r < exact_rows; ++r) {
                        sflint::fmpz_set(
                                sflint::fmpz_mat_entry(
                                        sflint::FmpzMatRef(stack), r, j),
                                sflint::fmpz_mat_entry(
                                        sflint::FmpzMatConstRef(exact), r,
                                        j));
                    }
                    fmpz_sub(sflint::fmpz_mat_entry(sflint::FmpzMatRef(stack),
                                                    exact_rows, j)
                                     .raw(),
                             sflint::fmpz_mat_entry(
                                     sflint::FmpzMatConstRef(coefficients), b,
                                     j)
                                     .raw(),
                             sflint::fmpz_mat_entry(
                                     sflint::FmpzMatConstRef(transform_rows),
                                     b, j)
                                     .raw());
                }
                assert(fmpz_mat_rank(stack.raw()) == exact_rows);
            }
        }
        {
            sflint::FmpzMat refused(0, 0);
            assert(!silex::detail::relation_saturation_beta_coefficients(
                    refused, context, grh_units, sflint::FmpzConstRef(ell)));
        }
        {
            // The rows solved for this presentation are kept: a second call
            // returns the same rows without another solve.
            const slong runs =
                    silex::detail::TestHookAccess::saturation_beta_solve_runs();
            sflint::FmpzMat again(0, 0);
            assert(silex::detail::relation_saturation_beta_coefficients(
                    again, context, units, sflint::FmpzConstRef(ell)));
            assert(sflint::fmpz_mat_equal(
                    sflint::FmpzMatConstRef(again),
                    sflint::FmpzMatConstRef(coefficients)));
            assert(silex::detail::TestHookAccess::saturation_beta_solve_runs() ==
                   runs);
        }
        assert(sflint::fmpz_mat_nrows(sflint::FmpzMatConstRef(coefficients)) ==
               beta_count);
        for (slong b = 0; b < beta_count; ++b) {
            // difference stacks the exact kernel basis, the other two the
            // basis the beta rows were size-reduced against.
            sflint::FmpzMat difference(exact_rows + 1, relation_count);
            sflint::FmpzMat raw_stack(kernel_rows + 1, relation_count);
            sflint::FmpzMat reduced_stack(kernel_rows + 1, relation_count);
            for (slong r = 0; r < exact_rows; ++r) {
                for (slong j = 0; j < relation_count; ++j) {
                    sflint::fmpz_set(
                            sflint::fmpz_mat_entry(
                                    sflint::FmpzMatRef(difference), r, j),
                            sflint::fmpz_mat_entry(
                                    sflint::FmpzMatConstRef(exact), r, j));
                }
            }
            for (slong r = 0; r < kernel_rows; ++r) {
                for (slong j = 0; j < relation_count; ++j) {
                    const sflint::FmpzConstRef entry = sflint::fmpz_mat_entry(
                            sflint::FmpzMatConstRef(kernel), r, j);
                    for (sflint::FmpzMat* stack : {&raw_stack, &reduced_stack}) {
                        sflint::fmpz_set(sflint::fmpz_mat_entry(
                                                 sflint::FmpzMatRef(*stack),
                                                 r, j),
                                         entry);
                    }
                }
            }
            for (slong j = 0; j < relation_count; ++j) {
                const sflint::FmpzConstRef raw_entry = sflint::fmpz_mat_entry(
                        sflint::FmpzMatConstRef(raw),
                        beta_indices[static_cast<std::size_t>(b)], j);
                const sflint::FmpzConstRef reduced_entry =
                        sflint::fmpz_mat_entry(
                                sflint::FmpzMatConstRef(coefficients), b, j);
                sflint::fmpz_set(sflint::fmpz_mat_entry(
                                         sflint::FmpzMatRef(raw_stack),
                                         kernel_rows, j),
                                 raw_entry);
                sflint::fmpz_set(sflint::fmpz_mat_entry(
                                         sflint::FmpzMatRef(reduced_stack),
                                         kernel_rows, j),
                                 reduced_entry);
                fmpz_sub(sflint::fmpz_mat_entry(
                                 sflint::FmpzMatRef(difference),
                                 exact_rows, j)
                                 .raw(),
                         raw_entry.raw(), reduced_entry.raw());
            }
            assert(fmpz_mat_rank(difference.raw()) == exact_rows);
            sflint::FmpzMat d(0, 0);
            sflint::FmpzMat lambda(0, 0);
            assert(silex::detail::integral_gram_schmidt(
                    d, lambda, sflint::FmpzMatConstRef(reduced_stack)));
            assert(relation_saturation_test_size_reduced(d, lambda,
                                                         kernel_rows));
            assert(silex::detail::integral_gram_schmidt(
                    d, lambda, sflint::FmpzMatConstRef(raw_stack)));
            raw_size_reduced =
                    raw_size_reduced &&
                    relation_saturation_test_size_reduced(d, lambda,
                                                          kernel_rows);
        }
        const bool include_torsion = ell_value == 2;
        const slong rows = beta_count + 1 + (include_torsion ? 1 : 0);

        std::vector<std::vector<ulong>> raw_columns;
        std::vector<std::vector<ulong>> reduced_columns;
        ulong rank = 0;
        for (ulong q = 2; q <= 10000 && rank < static_cast<ulong>(rows);
             q = n_nextprime(q, 1)) {
            if ((q - 1) % ell_ui != 0) {
                continue;
            }
            sflint::Fmpz rational_prime;
            sflint::fmpz_set_ui(sflint::FmpzRef(rational_prime), q);
            silex::PrimeIdealList above;
            assert(silex::decompose_prime(
                    above, maximal_order,
                    sflint::FmpzConstRef(rational_prime)));
            for (slong k = 0; k < above.size() &&
                              rank < static_cast<ulong>(rows);
                 ++k) {
                const silex::PrimeIdeal* prime = above.at(k);
                assert(prime != nullptr);
                if (prime->residue_degree() != 1) {
                    continue;
                }
                silex::ResidueField residue_field(*prime);
                assert(residue_field.is_defined());
                silex::ResidueFieldElement image(residue_field);

                // Primes dividing a relation generator, a beta row or a unit
                // give no character; skip them.
                std::vector<ulong> relation_characters;
                bool coprime = true;
                for (const silex::Element& generator : generators) {
                    ulong character = 0;
                    coprime = image.set_element(generator) &&
                              relation_saturation_test_character(
                                      character, image,
                                      sflint::FmpzConstRef(ell));
                    if (!coprime) {
                        break;
                    }
                    relation_characters.push_back(character);
                }
                std::vector<ulong> raw_column;
                std::vector<ulong> reduced_column;
                for (slong b = 0; coprime && b < beta_count; ++b) {
                    sflint::Fmpz sum;
                    for (slong j = 0; j < relation_count; ++j) {
                        sflint::fmpz_addmul_ui(
                                sflint::FmpzRef(sum),
                                sflint::fmpz_mat_entry(
                                        sflint::FmpzMatConstRef(raw),
                                        beta_indices[static_cast<std::size_t>(
                                                b)],
                                        j),
                                relation_characters[static_cast<std::size_t>(
                                        j)]);
                    }
                    raw_column.push_back(fmpz_fdiv_ui(sum.raw(), ell_ui));
                    ulong character = 0;
                    coprime = image.set_factored_element(
                                      reduced[static_cast<std::size_t>(b)]) &&
                              relation_saturation_test_character(
                                      character, image,
                                      sflint::FmpzConstRef(ell));
                    reduced_column.push_back(character);
                }
                ulong unit_character = 0;
                coprime = coprime &&
                          image.set_factored_element(fundamental_unit) &&
                          relation_saturation_test_character(
                                  unit_character, image,
                                  sflint::FmpzConstRef(ell));
                ulong torsion_character = 0;
                coprime = coprime &&
                          (!include_torsion ||
                           (image.set_order_element(torsion) &&
                            relation_saturation_test_character(
                                    torsion_character, image,
                                    sflint::FmpzConstRef(ell))));
                if (!coprime) {
                    continue;
                }
                raw_column.push_back(unit_character);
                reduced_column.push_back(unit_character);
                if (include_torsion) {
                    raw_column.push_back(torsion_character);
                    reduced_column.push_back(torsion_character);
                }
                raw_columns.push_back(std::move(raw_column));
                reduced_columns.push_back(std::move(reduced_column));

                rank = relation_saturation_test_rank_mod(reduced_columns,
                                                         rows, ell_ui);
                assert(rank == relation_saturation_test_rank_mod(
                                       raw_columns, rows, ell_ui));
            }
        }
        assert(rank == static_cast<ulong>(rows));
        assert(raw_columns.size() > 1);
    }
    {
        // Rows solved for one presentation are kept until it changes.  The
        // context's class_group debug checks run here (in builds with debug
        // checks), including the one on the stored rows' column count.
        silex::DiagnosticsContext diagnostics;
        diagnostics.debug_level = silex::DebugLevel::cheap;
        diagnostics.debug_modules = silex::diagnostics_module_bit(
                silex::DiagnosticsModule::class_group);
        slong debug_failures = 0;
        diagnostics.debug_failure_user = &debug_failures;
        diagnostics.debug_failure_callback =
                [](void* user, silex::DiagnosticsModule, silex::DebugLevel,
                   const char*, const char*, int, const char*,
                   const char*) noexcept { ++*static_cast<slong*>(user); };
        context.set_diagnostics(&diagnostics);

        sflint::Fmpz two;
        sflint::Fmpz fifty_three;
        sflint::fmpz_set_si(sflint::FmpzRef(two), 2);
        sflint::fmpz_set_si(sflint::FmpzRef(fifty_three), 53);
        // The order is 212 = 2^2 * 53: some invariant divisible by 2 is
        // not divisible by 53 and some is divisible by both, so the rows for
        // 2 after those for 53 are partly stored and partly solved.
        bool shared = false;
        bool two_only = false;
        for (slong i = 0; i < context.invariant_count(); ++i) {
            assert(context.invariant(sflint::FmpzRef(value), i));
            const bool by_two = sflint::fmpz_divisible(
                    sflint::FmpzConstRef(value), sflint::FmpzConstRef(two));
            const bool by_fifty_three = sflint::fmpz_divisible(
                    sflint::FmpzConstRef(value),
                    sflint::FmpzConstRef(fifty_three));
            shared = shared || (by_two && by_fifty_three);
            two_only = two_only || (by_two && !by_fifty_three);
        }
        assert(shared && two_only);

        // Republishing the presentation empties the store: the next call
        // solves again, here every row for 2 at once.
        const slong runs =
                silex::detail::TestHookAccess::saturation_beta_solve_runs();
        assert(context.publish_presentation());
        sflint::FmpzMat solved_at_once(0, 0);
        assert(silex::detail::relation_saturation_beta_coefficients(
                solved_at_once, context, units, sflint::FmpzConstRef(two)));
        assert(silex::detail::TestHookAccess::saturation_beta_solve_runs() ==
               runs + 1);

        // Again from an empty store, first the rows for 53, then those for
        // 2: one solve each, the second only for the rows not yet stored,
        // and the same rows as the solve of all of them at once.
        assert(context.publish_presentation());
        sflint::FmpzMat first(0, 0);
        assert(silex::detail::relation_saturation_beta_coefficients(
                first, context, units, sflint::FmpzConstRef(fifty_three)));
        assert(silex::detail::TestHookAccess::saturation_beta_solve_runs() ==
               runs + 2);
        sflint::FmpzMat partly_stored(0, 0);
        assert(silex::detail::relation_saturation_beta_coefficients(
                partly_stored, context, units, sflint::FmpzConstRef(two)));
        assert(silex::detail::TestHookAccess::saturation_beta_solve_runs() ==
               runs + 3);
        assert(sflint::fmpz_mat_equal(
                sflint::FmpzMatConstRef(partly_stored),
                sflint::FmpzMatConstRef(solved_at_once)));

        context.set_diagnostics(nullptr);
        assert(debug_failures == 0);
    }
    // The fixture exercises the reduction: some raw row is not size-reduced.
    assert(!raw_size_reduced);

    return 0;
}

int main() {
    test_certification_metadata_defaults_and_invalidation();
    test_factor_base_generation_metadata();
    test_factor_base_honesty_receipt_requires_canonical_bound();
    test_append_and_publish();
    test_context_keeps_parent_order_alive();
    test_append_rejects_wrong_factor_base();
    test_set_relation_matrix_preserves_on_failure();
    test_relation_kernel_unit_witness();
    test_relation_kernel_unit_follows_republished_presentation();
    test_compact_power_fmpz_exponent_guard();
    test_goal_publication_waits_for_kernel_target();
    test_relation_sources_reset_with_factor_base();
    test_append_tracks_rank_and_skips_nonrefining_dependent_rows();
    test_keep_nonduplicate_skips_exact_repeat_only();
    test_refill_pair_relation_skips_torsion_quotient_only();
    test_refill_pair_relation_uses_full_root_of_unity_order();
    test_refill_pair_relation_kept_above_degree_three();
    test_generator_associate_precheck_skips_associates();
    test_generator_associate_precheck_off_above_degree_cap();
    test_small_lll_torsion_orbit_skip_keeps_counters();
    test_small_lll_order_basis_norm_keeps_relations();
    test_build_norm_prefilter_order_basis_flag();
    test_publish_matches_relation_lattice_after_mixed_appends();
    test_republish_with_unchanged_basis_matches_fresh_presentation();
    test_append_keeps_index_refining_dependent_rows();
    test_factor_base_prime_search_masks();
    test_nonprincipal_indices_one_pass_matches_per_prime();
    test_compute_candidate_coordinate_search();
    test_compute_candidate_skips_principal_prime_lattice_search();
    test_compute_candidate_ideal_lattice_search();
    test_compute_candidate_small_quadratic_policy();
    test_compute_candidate_proven_quadratic();
    test_detail_ideal_shortcuts_reach_labelled_dlog_as_true_ideals();
    test_certify_real_quadratic_clears_saturation_records();
    test_default_maximal_quadratic_proven_policy();
    test_nonmaximal_quadratic_candidate_rejection_preserves_output();
    test_try_certify_with_units_zeta_quadratic();
    test_compute_candidate_random_product_relation_cubic();
    test_one_large_prime_match_cubic();
    test_large_prime_match_compares_prime_ideals_cubic();
    test_deferred_large_prime_match_cubic(false);
    test_deferred_large_prime_match_cubic(true);
    test_deferred_large_prime_distinct_primes_cubic(false);
    test_deferred_large_prime_distinct_primes_cubic(true);
    test_direct_partial_row_exact_valuation_cubic();
    test_direct_partial_row_deduced_last_valuation();
    test_smooth_norm_partial_matches_full_factorization();
    test_smooth_norm_partial_two_primes_over_one_prime();
    test_compute_candidate_post_finite_refinement_cubic();
    test_compute_candidate_relation_kernel_target_quadratic();
    test_compute_candidate_relation_kernel_target_shifted_quadratic();
    test_compute_candidate_relation_kernel_target_quintic();
    test_relation_saturation_proof_with_units_degree_one();
    test_relation_saturation_bounded_append_with_units_degree_one();
    test_saturation_relations_match_refactored_generator();
    test_relation_saturation_candidate_filter_degree_one();
    test_relation_saturation_candidate_filter_count_gate();
    test_relation_saturation_round_settled_rows();
    test_prepared_order_rows_reused_by_transaction();
#if defined(SILEX_ENABLE_PROFILING) && SILEX_ENABLE_PROFILING
    test_relation_saturation_scan_skips_settled_rows();
    test_pivot_search_draws_ideal_per_pivot_cubic();
    test_pivot_search_draws_one_ideal_per_pass_degree_32();
    test_grh_partial_relations_take_smooth_norm_route();
#endif
    test_pivot_search_pass_random_ideal_degree_gate();
    test_relation_saturation_index_bound_with_units_degree_one();
    test_relation_saturation_index_bound_checks_nondivisor_primes();
    test_relation_saturation_candidate_filter_minus_23();
    test_relation_saturation_candidate_filter_needs_nice_polynomial();
    test_degree_one_quotient_log_row_word_size_matches_general();
    test_saturation_candidates_skip_bad_prime_of_nonmonic_polynomial();
    test_saturation_candidates_skip_content_prime_of_nonmonic_polynomial();
    test_saturation_candidates_skip_equation_order_index_divisor();
    test_saturation_candidates_accept_nonintegral_polynomial();
    test_relation_saturation_index_bounded_status_needs_unconditional_bound();
    test_validation_exact_index_saturation_status_follows_generation();
    test_exact_order_certification_failure_restores_generation_check();
    test_quadratic_first_site_saturation_decides_above_31();
    test_saturation_promotion_requires_every_class_order_prime();
    test_relation_saturation_completes_prime_by_prime();
    test_saturation_proof_paths_differ();
    test_class_unit_zeta_keeps_complete_saturation_records();
    test_try_certify_with_units_analytic_keeps_complete_saturation_records();
    test_analytic_class_unit_proof_requires_factor_base_generation();
    test_relation_saturation_analytic_index_bound_with_units_degree_one();
    test_zeta_bf_degree_one_verifies_relation_saturation();
    test_analytic_index_bound_keeps_complete_saturation_records();
    test_analytic_index_one_routes_clear_saturation_proof_records();
    test_low_bound_generation_check_does_not_promote();
    test_relation_saturation_size_reduce_row();
    test_relation_saturation_beta_rows_size_reduced();
    test_relation_saturation_call_orders_above_crossover();
    test_relation_saturation_subset_attempt_crossover();
    test_relation_saturation_kernel_basis_first_phase();
    test_relation_saturation_kernel_basis_fallbacks();
    test_relation_saturation_kernel_basis_extension_route();
    test_relation_saturation_kernel_basis_reuse_and_invalidation();
    test_relation_saturation_kernel_fallbacks_keep_proven_result();
    test_grh_request_takes_belabas_friedman_residue();
    test_exact_route_keeps_verified_ell_local_proof();
    test_bounded_saturation_keeps_proven_metadata();
    test_compute_candidate_preserves_on_failure();
    test_move_and_swap();
    test_grh_provenance_records();
    test_honesty_reuses_recorded_generation_requirement();
    test_transaction_keeps_generation_requirement();
    test_grh_generation_bound_bach_fallback();
    test_twin_class_generation_routes();
    test_imaginary_quadratic_structure_certificate_route();
    test_imaginary_quadratic_proven_large_witness_forms();
    test_imaginary_quadratic_structure_certificate_rejects_subgroup();
    test_factor_base_size_limit_fails_closed();
    test_grh_relation_search_size_limit_reason();
    test_class_unit_index_routes_share_normalization();
    test_exact_quadratic_index_below_one_fails_closed();
    test_validation_loop_exact_index_status_follows_request();
    test_class_unit_provenance_after_context_reuse();
    test_real_quadratic_conditional_hr_records_belabas_friedman();
    return 0;
}
