#include "class_unit_transaction_internal.hpp"

#include "../class_group/relation_search_driver_internal.hpp"
#include "../class_group/relation_factor_base_plan_internal.hpp"
#include "../factor_base/factor_base_internal.hpp"

#include <silex/diagnostics.hpp>
#include <silex/signature.hpp>

#include <chrono>
#include <utility>

namespace silex::detail {
namespace {

constexpr slong kMinimumFactorBaseSize = 20;

std::size_t stage_index(ClassUnitStage stage) noexcept {
    return static_cast<std::size_t>(stage);
}

// Builds `base` as build_prime_ideal_norm_bounded(bound) through the shared
// decomposition cache and checks that every prime ideal in it has positive
// residue degree.
bool build_checked_norm_bounded_base(
        FactorBase& base,
        const Order& order,
        flint::FmpzConstRef bound,
        detail::PrimeDecompositionCache& decompositions,
        const DiagnosticsContext* diagnostics) noexcept {
    FactorBase built(order);
    if (!built.is_defined() ||
        !detail::FactorBaseBlockAccess::build_prime_ideal_norm_bounded_cached(
                built, bound, decompositions, diagnostics)) {
        return false;
    }
    for (slong i = 0; i < built.length(); ++i) {
        const PrimeIdeal* prime = built.prime_at(i);
        if (prime == nullptr || prime->residue_degree() <= 0) {
            return false;
        }
    }
    base.swap(built);
    return true;
}

// Number of prime ideals in `base` that are not inert (residue degree below
// the degree n), and in `nth_norm`, when `base` has at least n of them, the
// n-th smallest of their norms (the reference's nthideal, buch2.c
// 2.17.3:604-637, skips the inert primes the same way).
bool non_inert_prime_norms(slong& count,
                           flint::Fmpz& nth_norm,
                           const FactorBase& base,
                           slong degree) noexcept {
    count = 0;
    if (degree < 1 || degree > kGrhSmallFieldMaxDegree) {
        return false;
    }
    flint::Fmpz smallest[kGrhSmallFieldMaxDegree];
    flint::Fmpz norm;
    for (slong i = 0; i < base.length(); ++i) {
        const PrimeIdeal* prime = base.prime_at(i);
        if (prime == nullptr || !prime->norm(flint::FmpzRef(norm))) {
            return false;
        }
        if (prime->residue_degree() >= degree) {
            continue;
        }
        const slong kept = count < degree ? count : degree;
        ++count;
        if (kept == degree &&
            flint::fmpz_cmp(flint::FmpzConstRef(norm),
                            flint::FmpzConstRef(smallest[degree - 1])) >= 0) {
            continue;
        }
        slong j = kept < degree ? kept : degree - 1;
        while (j > 0 && flint::fmpz_cmp(flint::FmpzConstRef(norm),
                                        flint::FmpzConstRef(
                                                smallest[j - 1])) < 0) {
            smallest[j].swap(smallest[j - 1]);
            --j;
        }
        flint::fmpz_set(flint::FmpzRef(smallest[j]),
                        flint::FmpzConstRef(norm));
    }
    if (count >= degree) {
        flint::fmpz_set(flint::FmpzRef(nth_norm),
                        flint::FmpzConstRef(smallest[degree - 1]));
    }
    return true;
}

// Fills `small_field` for a degree 2 or 3 order once grh_factor_base_bound
// has found the minimum-size bound `minimum_bound` and its base
// `minimum_base`; see GrhSmallFieldBase.  `grh_bound_base`, when defined, is
// the base at the GRH bound `grh_bound` and may be taken over.  Returns
// false on an internal failure; `small_field` is then left unselected and
// the transaction runs on the minimum-size base alone, as when no smaller
// bound exists.
bool select_small_field_base(
        GrhSmallFieldBase& small_field,
        const Order& order,
        const FactorBase& minimum_base,
        FactorBase& grh_bound_base,
        flint::FmpzConstRef grh_bound,
        flint::FmpzConstRef minimum_bound,
        detail::PrimeDecompositionCache& decompositions,
        const DiagnosticsContext* diagnostics) noexcept {
    small_field.selected = false;
    small_field.fallback_base_length = minimum_base.length();
    small_field.have_requirement = proven_generation_requirement(
            flint::FmpzRef(small_field.requirement),
            small_field.requirement_route, order);
    if (!small_field.have_requirement) {
        // Without the requirement the floor is unknown: keep the
        // minimum-size base, whose generation record is today's.
        return true;
    }
    const slong degree = order.degree();
    flint::Fmpz target;
    flint::fmpz_set(flint::FmpzRef(target), grh_bound);
    if (flint::fmpz_cmp(flint::FmpzConstRef(small_field.requirement),
                        flint::FmpzConstRef(target)) > 0) {
        flint::fmpz_set(flint::FmpzRef(target),
                        flint::FmpzConstRef(small_field.requirement));
    }
    if (flint::fmpz_cmp(flint::FmpzConstRef(target), minimum_bound) >= 0) {
        return true;
    }
    FactorBase base;
    if (grh_bound_base.is_defined() &&
        flint::fmpz_equal(flint::FmpzConstRef(target), grh_bound)) {
        base.swap(grh_bound_base);
    } else if (!build_checked_norm_bounded_base(
                       base, order, flint::FmpzConstRef(target),
                       decompositions, diagnostics)) {
        return false;
    }
    slong count = 0;
    flint::Fmpz nth_norm;
    if (!non_inert_prime_norms(count, nth_norm, base, degree)) {
        return false;
    }
    if (count < degree) {
        // Raise the bound to the norm of the degree-th non-inert prime
        // ideal, read from the minimum-size base (which holds every prime
        // ideal of norm at most minimum_bound).
        if (!non_inert_prime_norms(count, nth_norm, minimum_base, degree)) {
            return false;
        }
        if (count < degree ||
            flint::fmpz_cmp(flint::FmpzConstRef(nth_norm), minimum_bound) >=
                    0) {
            return true;
        }
        flint::fmpz_set(flint::FmpzRef(target),
                        flint::FmpzConstRef(nth_norm));
        if (!build_checked_norm_bounded_base(
                    base, order, flint::FmpzConstRef(target), decompositions,
                    diagnostics)) {
            return false;
        }
    }
    flint::fmpz_set(flint::FmpzRef(small_field.bound),
                    flint::FmpzConstRef(target));
    small_field.base.swap(base);
    small_field.selected = true;
    return true;
}

double elapsed_milliseconds(
        std::chrono::steady_clock::time_point start) noexcept {
    const auto elapsed = std::chrono::steady_clock::now() - start;
    return std::chrono::duration<double, std::milli>(elapsed).count();
}

bool select_policy(
        ClassUnitExecutionPolicy& policy,
        flint::Fmpz& selected_bound,
        RelationFactorBasePlan& relation_factor_base_plan,
        FactorBase& grh_norm_bounded_base,
        GrhSmallFieldBase& grh_small_field,
        const Order& order,
        flint::FmpzConstRef requested_bound,
        const ClassGroupComputeOptions& options) noexcept {
    policy = ClassUnitExecutionPolicy{};
    relation_factor_base_plan = RelationFactorBasePlan{};
    if ((options.requested_certification != CertificationMode::grh &&
         options.requested_certification != CertificationMode::proven) ||
        order.parent() == nullptr || !order.is_maximal() ||
        order.degree() <= 0) {
        return false;
    }

    Signature signature_value;
    flint::Fmpz discriminant;
    if (!signature(signature_value, *order.parent()) ||
        signature_value.degree() != order.degree() ||
        !order.discriminant(flint::FmpzRef(discriminant)) ||
        flint::fmpz_is_zero(flint::FmpzConstRef(discriminant))) {
        return false;
    }

    policy.degree = order.degree();
    policy.unit_rank = signature_value.r1() + signature_value.r2() - 1;
    policy.discriminant_bits =
            static_cast<slong>(fmpz_bits(discriminant.raw()));
    // Degree one has an exact native class/unit route.  In particular, do not
    // send a GRH request through the positive-discriminant Bach-bound/LLL
    // policy: its discriminant-one bound is not a relation-search input.  The
    // exact result is relabelled conservatively at the transaction boundary.
    if (options.requested_certification == CertificationMode::grh &&
        policy.degree != 1) {
        if (!grh_factor_base_bound(
                    selected_bound, order, options.diagnostics,
                    &policy.grh_generation_bound,
                    &policy.grh_generation_basis,
                    &grh_norm_bounded_base, &grh_small_field)) {
            return false;
        }
        policy.factor_base_bound =
                NativeFactorBaseBoundStrategy::grh;
        policy.factor_base = NativeFactorBaseStrategy::norm_bounded;
        policy.relations = NativeRelationStrategy::lll;
        policy.units = policy.unit_rank == 0
                ? NativeUnitStrategy::rank_zero
                : NativeUnitStrategy::class_relation;
        policy.continuation = NativeContinuationStrategy::lll;
        policy.validation = NativeValidationStrategy::shared_exact;
        flint::fmpz_set(
                flint::FmpzRef(policy.selected_factor_base_bound),
                flint::FmpzConstRef(selected_bound));
        policy.selected = true;
        return true;
    }

    policy.factor_base_bound = NativeFactorBaseBoundStrategy::requested;
    policy.factor_base = NativeFactorBaseStrategy::complete;
    policy.relations = NativeRelationStrategy::native_experimental;
    const bool quadratic_relation_completion_table =
            order.degree() == 2;
    if (policy.unit_rank == 0) {
        policy.units = NativeUnitStrategy::rank_zero;
        policy.continuation = NativeContinuationStrategy::native_target_growth;
    } else if (order.degree() == 2 && policy.unit_rank == 1) {
        policy.relations = NativeRelationStrategy::relation_completion_table;
        policy.units = NativeUnitStrategy::quadratic_rank_one;
        policy.continuation = NativeContinuationStrategy::native_target_growth;
    } else {
        policy.units = NativeUnitStrategy::class_relation;
        policy.continuation = NativeContinuationStrategy::lll;
    }
    policy.validation = NativeValidationStrategy::shared_exact;

    flint::fmpz_set(flint::FmpzRef(selected_bound), requested_bound);
    if (quadratic_relation_completion_table || order.degree() >= 3) {
        const bool specialized_imaginary_quadratic =
                order.degree() == 2 && policy.unit_rank == 0 &&
                order.parent()->backend_kind() ==
                        NumberFieldBackendKind::quadratic;
        const bool plan_built = specialized_imaginary_quadratic
                ? relation_search::
                          build_maximal_imaginary_quadratic_factor_base_plan(
                                  relation_factor_base_plan, order,
                                  options.diagnostics)
                : relation_search::build_relation_factor_base_plan(
                          relation_factor_base_plan, order,
                          options.diagnostics);
        if (!plan_built) {
            return false;
        }
        flint::fmpz_set(flint::FmpzRef(selected_bound),
                        flint::FmpzConstRef(
                                relation_factor_base_plan.working_bound));
        policy.factor_base_bound =
                NativeFactorBaseBoundStrategy::relation_completion;
        policy.factor_base =
                NativeFactorBaseStrategy::relation_completion;
        policy.relations = order.degree() == 2
                ? NativeRelationStrategy::relation_completion_table
                : NativeRelationStrategy::relation_completion_prepass;
        if (order.degree() >= 3 &&
            native_hnf_unit_strategy_for_signature(
                    policy.degree, policy.unit_rank)) {
            policy.units = NativeUnitStrategy::hnf;
            policy.continuation =
                    NativeContinuationStrategy::regulator_multiple_reconstruction;
        }
    }
    flint::fmpz_set(flint::FmpzRef(policy.selected_factor_base_bound),
                    flint::FmpzConstRef(selected_bound));
    policy.selected = true;
    return true;
}

}  // namespace

bool grh_factor_base_bound(
        flint::Fmpz& out,
        const Order& order,
        const DiagnosticsContext* diagnostics,
        flint::Fmpz* generation_bound,
        ClassGroupGenerationBasis* generation_basis,
        FactorBase* norm_bounded_base,
        GrhSmallFieldBase* small_field) noexcept {
    SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::class_group,
                        "class_group.grh_factor_base_bound");
    if (small_field != nullptr) {
        small_field->selected = false;
    }
    bool bach_selected = false;
    bool bound_computed = false;
    {
        SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::class_group,
                            "class_group.grh_factor_base_bound.bound");
        bound_computed = grh_factor_base_bound_with_diagnostics(
                flint::FmpzRef(out), order, diagnostics, &bach_selected);
    }
    if (!bound_computed) {
        return false;
    }
    if (generation_basis != nullptr) {
        *generation_basis = bach_selected ? ClassGroupGenerationBasis::bach
                                          : ClassGroupGenerationBasis::bdf;
    }
    if (generation_bound != nullptr) {
        flint::fmpz_set(flint::FmpzRef(*generation_bound),
                        flint::FmpzConstRef(out));
    }
    // Each doubling rebuilds the base from p = 2 in the same order as a
    // fresh build_prime_ideal_norm_bounded(out); the decompositions of the
    // rational primes an earlier probe reached are reused, not recomputed.
    detail::PrimeDecompositionCache decompositions;
    const bool small_field_wanted = small_field != nullptr &&
            order.degree() >= 2 && order.degree() <= kGrhSmallFieldMaxDegree;
    // The base at the undoubled GRH bound, kept for the small-field base
    // when that base is below the minimum size.
    FactorBase grh_bound_base;
    flint::Fmpz grh_bound;
    flint::fmpz_set(flint::FmpzRef(grh_bound), flint::FmpzConstRef(out));
    for (bool first_probe = true;; first_probe = false) {
        // One probe per doubling of the bound: the scope's call count is the
        // number of probes.
        SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::class_group,
                            "class_group.grh_factor_base_bound.probe");
        FactorBase probe(order);
        if (!build_checked_norm_bounded_base(probe, order,
                                             flint::FmpzConstRef(out),
                                             decompositions, diagnostics)) {
            return false;
        }
        if (probe.length() > kMinimumFactorBaseSize) {
            if (small_field_wanted &&
                !select_small_field_base(*small_field, order, probe,
                                         grh_bound_base,
                                         flint::FmpzConstRef(grh_bound),
                                         flint::FmpzConstRef(out),
                                         decompositions, diagnostics)) {
                small_field->selected = false;
            }
            if (norm_bounded_base != nullptr) {
                norm_bounded_base->swap(probe);
            }
            return true;
        }
        if (first_probe && small_field_wanted) {
            grh_bound_base.swap(probe);
        }
        flint::fmpz_mul_2exp(flint::FmpzRef(out), flint::FmpzConstRef(out),
                             UWORD(1));
    }
}

FactorBase* grh_norm_bounded_base_for(
        ClassUnitTransactionContext* context,
        const Order& order,
        flint::FmpzConstRef bound) noexcept {
    if (context == nullptr || context->grh_norm_bounded_base == nullptr ||
        context->grh_norm_bounded_base_bound == nullptr ||
        !context->grh_norm_bounded_base->is_defined() ||
        !same_order_parent(context->grh_norm_bounded_base->parent(),
                           &order) ||
        !flint::fmpz_equal(
                flint::FmpzConstRef(*context->grh_norm_bounded_base_bound),
                bound)) {
        return nullptr;
    }
    return context->grh_norm_bounded_base;
}

void ClassUnitTransactionAccess::set_run_context(
        ClassGroupContext& context,
        ClassUnitTransactionContext* run_context) noexcept {
    context.class_unit_transaction_context_ = run_context;
}

void ClassUnitTransactionAccess::record_validation_outcome(
        ClassGroupContext& context, const char* outcome_name) noexcept {
    ClassUnitTransactionContext* const run_context =
            context.class_unit_transaction_context_;
    if (run_context != nullptr) {
        run_context->audit.last_validation_outcome = outcome_name;
    }
}

ZetaBfResidueDegreeCache*
ClassUnitTransactionAccess::relation_factor_base_plan_residue_degrees(
        ClassGroupContext& context,
        const Order& order) noexcept {
    ClassUnitTransactionContext* const run_context =
            context.class_unit_transaction_context_;
    return run_context != nullptr &&
                   run_context->relation_factor_base_plan != nullptr &&
                   same_order_parent(context.parent(), &order)
            ? silex::detail::relation_factor_base_plan_residue_degrees(
                      *run_context->relation_factor_base_plan, order)
            : nullptr;
}

bool ClassGroupRelationSearchAccess::defer_native_goal_publication(
        const ClassGroupContext& context) noexcept {
    const ClassUnitTransactionContext* const run_context =
            context.class_unit_transaction_context_;
    return run_context != nullptr &&
           !uses_class_unit_kernel(run_context);
}

void ClassGroupRelationSearchAccess::record_factor_base_honesty_failure(
        ClassGroupContext& context,
        FactorBaseHonestyFailure&& failure) noexcept {
    ClassUnitTransactionContext* const run_context =
            context.class_unit_transaction_context_;
    if (run_context != nullptr) {
        run_context->audit.factor_base_honesty_failure = std::move(failure);
    }
}

void ClassGroupRelationSearchAccess::clear_factor_base_honesty_failure(
        ClassGroupContext& context) noexcept {
    ClassUnitTransactionContext* const run_context =
            context.class_unit_transaction_context_;
    if (run_context != nullptr) {
        run_context->audit.factor_base_honesty_failure =
                FactorBaseHonestyFailure{};
        run_context->audit.factor_base_size_limit_exceeded = false;
    }
}

bool ClassGroupRelationSearchAccess::transaction_factor_base_honest(
        const ClassGroupContext& context,
        const FactorBase& base,
        flint::FmpzConstRef active_bound,
        flint::FmpzConstRef required_bound) noexcept {
    const ClassUnitTransactionContext* const run_context =
            context.class_unit_transaction_context_;
    if (run_context == nullptr) {
        return false;
    }
    const TransactionFactorBaseHonesty& kept =
            run_context->factor_base_honesty;
    return kept.base.is_defined() &&
           flint::fmpz_equal(flint::FmpzConstRef(kept.active_bound),
                             active_bound) &&
           flint::fmpz_equal(flint::FmpzConstRef(kept.required_bound),
                             required_bound) &&
           kept.base.equal(base);
}

void ClassGroupRelationSearchAccess::record_transaction_factor_base_honest(
        ClassGroupContext& context,
        const FactorBase& base,
        flint::FmpzConstRef active_bound,
        flint::FmpzConstRef required_bound) noexcept {
    ClassUnitTransactionContext* const run_context =
            context.class_unit_transaction_context_;
    if (run_context == nullptr) {
        return;
    }
    TransactionFactorBaseHonesty& kept = run_context->factor_base_honesty;
    if (!base.is_defined() || !kept.base.set(base)) {
        kept.base.clear();
        return;
    }
    flint::fmpz_set(flint::FmpzRef(kept.active_bound), active_bound);
    flint::fmpz_set(flint::FmpzRef(kept.required_bound), required_bound);
}

const char* class_unit_computation_failure_reason(
        const ClassUnitTransactionReport& audit) noexcept {
    if (audit.factor_base_size_limit_exceeded) {
        return "factor_base_size_limit_exceeded";
    }
    if (audit.factor_base_honesty_failure.recorded) {
        return "factor_base_honesty_unwitnessed";
    }
    return audit.relation_search_budget_cap != RelationSearchBudgetCap::none
            ? "relation_search_budget_exhausted"
            : "class_unit_computation_failed";
}

void ClassUnitTransactionReport::reset() noexcept {
    failure_stage = ClassUnitStage::none;
    failure_reason = nullptr;
    timing_ms.fill(0.0);
    timing_recorded.fill(false);
    policy = ClassUnitExecutionPolicy{};
    class_group_certification = CertificationMode::unknown;
    unit_group_certification = CertificationMode::unknown;
    unit_proof_status = ProofState::not_checked;
    regulator_proof_status = ProofState::not_checked;
    final_result_published = false;
    factor_base_honesty_failure = FactorBaseHonestyFailure{};
    last_validation_outcome = nullptr;
    factor_base_size_limit_exceeded = false;
    relation_search_budget_cap = RelationSearchBudgetCap::none;
}

void ClassUnitTransactionReport::record_timing(ClassUnitStage stage,
                                      double elapsed_ms) noexcept {
    const std::size_t index = stage_index(stage);
    if (index >= timing_ms.size()) {
        return;
    }
    timing_ms[index] += elapsed_ms;
    timing_recorded[index] = true;
}

const char* class_unit_stage_name(ClassUnitStage stage) noexcept {
    switch (stage) {
    case ClassUnitStage::none:
        return "none";
    case ClassUnitStage::factor_base_bound:
        return "factor_base_bound";
    case ClassUnitStage::factor_base_construction:
        return "factor_base_construction";
    case ClassUnitStage::relation_scheduling:
        return "relation_scheduling";
    case ClassUnitStage::relation_collection:
        return "relation_collection";
    case ClassUnitStage::matrix_hnf_publication:
        return "matrix_hnf_publication";
    case ClassUnitStage::class_group_publication:
        return "class_group_publication";
    case ClassUnitStage::unit_extraction:
        return "unit_extraction";
    case ClassUnitStage::regulator_computation:
        return "regulator_computation";
    case ClassUnitStage::saturation:
        return "saturation";
    case ClassUnitStage::analytic_bf_zeta_validation:
        return "analytic_bf_zeta_validation";
    case ClassUnitStage::relation_extension:
        return "relation_extension";
    case ClassUnitStage::certification:
        return "certification";
    case ClassUnitStage::final_result_publication:
        return "final_result_publication";
    case ClassUnitStage::total:
        return "total";
    case ClassUnitStage::count:
        break;
    }
    return "none";
}

bool native_hnf_unit_strategy_for_signature(
        slong degree,
        slong unit_rank) noexcept {
    // The measured source-backed crossover favors reference HNF for cubics,
    // rank-one quartics, totally real fields, and every installed
    // degree-six-or-larger family.
    return unit_rank > 0 &&
            (degree == 3 || (degree == 4 && unit_rank == 1) || degree >= 6 ||
             unit_rank == degree - 1);
}

namespace {

enum class ClassUnitAttemptOutcome : unsigned char {
    published,
    computation_failed,
    certification_incomplete,
};

// One class/unit computation at `bound` on fresh candidates.  `base`, when
// defined, is the norm-bounded base built at `bound` while selecting it and
// is taken over by the strict search-base build.  The proven generation
// requirement kept in `requirement`, when computed, seeds the run context.
// On `published` the candidates are swapped into `units` and
// `class_group`; otherwise neither is touched and the run context's report
// fields in `audit` name the failure.
ClassUnitAttemptOutcome run_class_unit_attempt(
        OrderUnitGroup& units,
        ClassGroupContext& class_group,
        const Order& order,
        flint::Fmpz& bound,
        FactorBase& base,
        const GrhSmallFieldBase& requirement,
        const ClassGroupComputeOptions& options,
        RelationFactorBasePlan* relation_factor_base_plan,
        slong precision,
        ClassUnitTransactionReport& audit) noexcept {
    ClassGroupContext candidate_class_group;
    OrderUnitGroup candidate_units;
    ClassUnitTransactionContext transaction_context{
            audit, relation_factor_base_plan, {}, {}, false};
    if (base.is_defined()) {
        transaction_context.grh_norm_bounded_base = &base;
        transaction_context.grh_norm_bounded_base_bound = &bound;
    }
    if (requirement.have_requirement) {
        transaction_context.generation_requirement.order = order;
        flint::fmpz_set(
                flint::FmpzRef(transaction_context.generation_requirement.bound),
                flint::FmpzConstRef(requirement.requirement));
        transaction_context.generation_requirement.route =
                requirement.requirement_route;
    }
    ClassUnitTransactionAccess::set_run_context(
            candidate_class_group, &transaction_context);
    const bool success = candidate_units.compute_with_class_group(
            candidate_class_group, order, flint::FmpzConstRef(bound), options,
            precision);
    ClassUnitTransactionAccess::set_run_context(candidate_class_group,
                                                nullptr);
    if (!success) {
        return ClassUnitAttemptOutcome::computation_failed;
    }
    if (candidate_class_group.certification_status() !=
                options.requested_certification ||
        candidate_units.certification_status() !=
                options.requested_certification) {
        return ClassUnitAttemptOutcome::certification_incomplete;
    }
    class_group.swap(candidate_class_group);
    units.swap(candidate_units);
    return ClassUnitAttemptOutcome::published;
}

}  // namespace

bool compute_class_unit_transaction(
        OrderUnitGroup& units,
        ClassGroupContext& class_group,
        const Order& order,
        flint::FmpzConstRef factor_base_bound,
        const ClassGroupComputeOptions& options,
        slong precision,
        ClassUnitTransactionReport& audit) noexcept {
    audit.reset();
    const auto total_start = std::chrono::steady_clock::now();
    if (options.requested_certification != CertificationMode::grh &&
        options.requested_certification != CertificationMode::proven) {
        audit.failure_stage = ClassUnitStage::certification;
        audit.failure_reason = "unsupported_certification_request";
        audit.record_timing(ClassUnitStage::total,
                            elapsed_milliseconds(total_start));
        return false;
    }

    ClassGroupComputeOptions transaction_options = options;
    flint::Fmpz transaction_factor_base_bound;
    RelationFactorBasePlan relation_factor_base_plan;
    FactorBase grh_norm_bounded_base;
    GrhSmallFieldBase grh_small_field;
    const auto factor_base_bound_start =
            std::chrono::steady_clock::now();
    if (!select_policy(
                audit.policy, transaction_factor_base_bound,
                relation_factor_base_plan, grh_norm_bounded_base,
                grh_small_field, order, factor_base_bound,
                transaction_options)) {
        audit.failure_stage = ClassUnitStage::factor_base_bound;
        audit.failure_reason = "execution_policy_selection_failed";
        audit.record_timing(
                ClassUnitStage::factor_base_bound,
                elapsed_milliseconds(factor_base_bound_start));
        audit.record_timing(ClassUnitStage::total,
                            elapsed_milliseconds(total_start));
        return false;
    }
    audit.record_timing(ClassUnitStage::factor_base_bound,
                        elapsed_milliseconds(factor_base_bound_start));

    RelationFactorBasePlan* const run_plan =
            options.requested_certification == CertificationMode::proven
            ? &relation_factor_base_plan
            : nullptr;
    ClassUnitAttemptOutcome outcome = ClassUnitAttemptOutcome::published;
    if (grh_small_field.selected) {
        // First attempt on the small-field base (GrhSmallFieldBase) under a
        // relation budget: at most as many relations as the minimum-size
        // base has prime ideals, so the attempt stays within the relation
        // count a full-rank presentation on that base needs anyway.  Any
        // failure of the attempt, budget or otherwise, discards it and runs
        // the transaction on the minimum-size base exactly as without the
        // attempt; only that run's outcome is reported.  The analytic
        // validation that accepts a grh result is the same on both bases.
        // The policy differs from the minimum-size run's only in the
        // selected bound, which the fallback restores.
        flint::fmpz_set(
                flint::FmpzRef(audit.policy.selected_factor_base_bound),
                flint::FmpzConstRef(grh_small_field.bound));
        ClassGroupComputeOptions small_field_options = transaction_options;
        if (grh_small_field.fallback_base_length <
            small_field_options.max_relations) {
            small_field_options.max_relations =
                    grh_small_field.fallback_base_length;
        }
        outcome = run_class_unit_attempt(
                units, class_group, order, grh_small_field.bound,
                grh_small_field.base, grh_small_field, small_field_options,
                run_plan, precision, audit);
        if (outcome != ClassUnitAttemptOutcome::published) {
            SILEX_PROFILE_EVENT(options.diagnostics,
                                DiagnosticsModule::class_group,
                                "class_unit.grh_small_field_fallback");
            SILEX_LOG(options.diagnostics, DiagnosticsModule::class_group,
                      LogLevel::detail,
                      "grh small-field factor base did not complete; "
                      "rerunning on the minimum-size base");
            flint::fmpz_set(
                    flint::FmpzRef(audit.policy.selected_factor_base_bound),
                    flint::FmpzConstRef(transaction_factor_base_bound));
            audit.factor_base_honesty_failure = FactorBaseHonestyFailure{};
            audit.last_validation_outcome = nullptr;
            audit.factor_base_size_limit_exceeded = false;
            audit.relation_search_budget_cap = RelationSearchBudgetCap::none;
        }
    }
    if (!grh_small_field.selected ||
        outcome != ClassUnitAttemptOutcome::published) {
        outcome = run_class_unit_attempt(
                units, class_group, order, transaction_factor_base_bound,
                grh_norm_bounded_base, grh_small_field, transaction_options,
                run_plan, precision, audit);
    }
    if (outcome == ClassUnitAttemptOutcome::computation_failed) {
        audit.failure_stage = ClassUnitStage::total;
        audit.failure_reason = class_unit_computation_failure_reason(audit);
        audit.record_timing(ClassUnitStage::total,
                            elapsed_milliseconds(total_start));
        return false;
    }
    if (outcome == ClassUnitAttemptOutcome::certification_incomplete) {
        audit.failure_stage = ClassUnitStage::certification;
        audit.failure_reason = "certification_incomplete";
        audit.record_timing(ClassUnitStage::total,
                            elapsed_milliseconds(total_start));
        return false;
    }

    audit.class_group_certification = class_group.certification_status();
    audit.unit_group_certification = units.certification_status();
    audit.unit_proof_status = class_group.unit_proof_status();
    audit.regulator_proof_status = class_group.regulator_proof_status();
    audit.final_result_published = true;
    audit.record_timing(ClassUnitStage::final_result_publication, 0.0);
    audit.record_timing(ClassUnitStage::total,
                        elapsed_milliseconds(total_start));
    return true;
}

}  // namespace silex::detail
