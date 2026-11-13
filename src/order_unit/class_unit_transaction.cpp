#include "class_unit_transaction_internal.hpp"
#include "compute_internal.hpp"

#include "../class_group/class_group_storage_internal.hpp"
#include "../class_group/cyclotomic_galois_images_internal.hpp"
#include "../class_group/cyclotomic_relative_class_number_internal.hpp"
#include "../class_group/relation_search_driver_internal.hpp"
#include "../class_group/relation_completion_scheduler_internal.hpp"
#include "../class_group/relation_factor_base_plan_internal.hpp"
#include "../class_group/relation_module_limits_internal.hpp"
#include "../class_group/class_group_certification_internal.hpp"
#include "../factor_base/factor_base_internal.hpp"

#include <silex/diagnostics.hpp>
#include <silex/flint/fmpz_poly.hpp>
#include <silex/flint/nmod_poly.hpp>
#include <silex/flint/nmod_poly_factor.hpp>
#include <silex/number_field.hpp>
#include <silex/signature.hpp>

#include <flint/fmpq_poly.h>
#include <flint/fmpz.h>
#include <flint/fmpz_poly.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_poly_factor.h>
#include <flint/ulong_extras.h>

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

}  // namespace

bool grh_small_field_guard_keeps_minimum_base(const Order& order) noexcept {
    // Primes from 101 up at which the defining polynomial is reduced.
    constexpr slong kGuardPrimes = 4;
    flint::Fmpz discriminant;
    if (!order.discriminant(flint::FmpzRef(discriminant))) {
        return false;
    }
    fmpz_abs(discriminant.raw(), discriminant.raw());
    if (fmpz_cmp_ui(discriminant.raw(), UWORD(1)) <= 0) {
        return false;
    }
    // fmpz_is_perfect_power does not promise the largest exponent (2^64 may
    // come back as (2^32)^2), so take roots until none is left.  Each root is
    // at most the square root of the previous value, so this ends.
    flint::Fmpz root;
    while (fmpz_is_perfect_power(root.raw(), discriminant.raw()) != 0 &&
           fmpz_cmp_ui(root.raw(), UWORD(1)) > 0) {
        fmpz_swap(discriminant.raw(), root.raw());
    }
    if (fmpz_is_probabprime(discriminant.raw()) != 0) {
        return false;
    }

    const NumberField* field = order.parent();
    const nf_struct* raw = field != nullptr ? field->raw_flint_field()
                                            : nullptr;
    if (raw == nullptr || fmpz_is_one(fmpq_poly_denref(raw->pol)) == 0) {
        return false;
    }
    flint::FmpzPoly polynomial;
    fmpq_poly_get_numerator(polynomial.raw(), raw->pol);
    const slong degree = fmpz_poly_degree(polynomial.raw());
    if (degree != order.degree() || degree > kGrhSmallFieldMaxDegree ||
        fmpz_is_one(fmpz_poly_lead(polynomial.raw())) == 0) {
        return false;
    }
    slong degrees[kGrhSmallFieldMaxDegree];
    slong* degree_data = degrees;
    ulong p = 100;
    for (slong tested = 0; tested < kGuardPrimes;) {
        p = n_nextprime(p, 1);
        flint::NmodPoly reduced(p);
        fmpz_poly_get_nmod_poly(reduced.raw(), polynomial.raw());
        if (nmod_poly_is_squarefree(reduced.raw()) == 0) {
            continue;
        }
        ++tested;
        flint::NmodPolyFactor classes;
        nmod_poly_factor_distinct_deg(classes.raw(), reduced.raw(),
                                      &degree_data);
        if (classes.raw()->num != 1) {
            return false;
        }
    }
    return true;
}

namespace {

// Fills `small_field` for an order of degree 2 to
// kGrhSmallFieldMaxDegree once grh_factor_base_bound
// has found the minimum-size bound `minimum_bound`, whose base has
// `minimum_base_length` prime ideals; see GrhSmallFieldBase.
// `grh_bound_base`, when defined, is
// the base at the GRH bound `grh_bound` and may be taken over.  Returns
// false on an internal failure; `small_field` is then left unselected and
// the transaction runs on the minimum-size base alone, as when no smaller
// bound exists.
bool select_small_field_base(
        GrhSmallFieldBase& small_field,
        const Order& order,
        slong minimum_base_length,
        FactorBase& grh_bound_base,
        flint::FmpzConstRef grh_bound,
        flint::FmpzConstRef minimum_bound,
        detail::PrimeDecompositionCache& decompositions,
        const DiagnosticsContext* diagnostics) noexcept {
    small_field.selected = false;
    small_field.fallback_base_length = minimum_base_length;
    small_field.have_requirement = proven_generation_requirement(
            flint::FmpzRef(small_field.requirement),
            small_field.requirement_route, order);
    // Through kGrhSmallFieldUnflooredMaxDegree the base is the reference's,
    // with no floor at R, so it does not need R; R is still kept, when
    // computed, for the transaction's builds.
    const bool floored = order.degree() > kGrhSmallFieldUnflooredMaxDegree ||
                         ComputeTestSeams::grh_small_field_floor_forced();
    if (floored && !small_field.have_requirement) {
        // Without the requirement the floor is unknown: keep the
        // minimum-size base, whose generation record is today's.
        return true;
    }
    flint::Fmpz target;
    flint::fmpz_set(flint::FmpzRef(target), grh_bound);
    // The floor at R applies only above kGrhSmallFieldUnflooredMaxDegree
    // and only when R <= B_min.  When R > B_min neither the B_min base nor
    // any smaller one reaches R, so both carry the same generation record
    // (unconditional generation unavailable, GRH generation at B_grh), and
    // the floor would only keep the base at B_min.  At R == B_min the B_min
    // base is verified to R and a smaller base would not be, so the floor
    // must still apply: the comparison is `<=`.
    if (floored &&
        flint::fmpz_cmp(flint::FmpzConstRef(small_field.requirement),
                        minimum_bound) <= 0 &&
        flint::fmpz_cmp(flint::FmpzConstRef(small_field.requirement),
                        flint::FmpzConstRef(target)) > 0) {
        flint::fmpz_set(flint::FmpzRef(target),
                        flint::FmpzConstRef(small_field.requirement));
    }
    if (flint::fmpz_cmp(flint::FmpzConstRef(target), minimum_bound) >= 0) {
        return true;
    }
    // The guard runs only where a smaller base is still possible, and before
    // nth_ideal_bound, which costs far more than the guard on the fields it
    // keeps on the minimum-size base.
    if (order.degree() > kGrhSmallFieldUnguardedMaxDegree &&
        grh_small_field_guard_keeps_minimum_base(order)) {
        return true;
    }
    // The reference raises the GRH bound to nthideal(n), n the degree
    // (Buchall_param, buch2.c 2.17.3:3823); the requirement floor above
    // kGrhSmallFieldUnflooredMaxDegree is Silex's.  The primes the factor-base probes decomposed are read from
    // their cache rather than factored again.
    flint::Fmpz nth_ideal;
    if (!relation_search::nth_ideal_bound(nth_ideal, order, diagnostics,
                                          &decompositions)) {
        return false;
    }
    if (flint::fmpz_cmp(flint::FmpzConstRef(nth_ideal),
                        flint::FmpzConstRef(target)) > 0) {
        flint::fmpz_set(flint::FmpzRef(target),
                        flint::FmpzConstRef(nth_ideal));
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

// The grh policy of a maximal imaginary quadratic order: the form backend
// (relation_completion_table, the reference quadclassunit relation search as the
// `proven` route ports it) on a base lifted to the GRH generation bound
// min(BDF, Bach), with the index-one acceptance grh requests use on these
// fields (exact class number below |D| = 2^34, Belabas-Friedman above;
// docs/specs/field-families.md, C3).  Returns false, leaving `policy`'s
// strategies unselected, when the order is not such an order, the test-only
// override forces the generic route, or the plan cannot be built; the
// caller then selects today's grh LLL policy.
bool select_grh_imaginary_quadratic_form_policy(
        ClassUnitExecutionPolicy& policy,
        flint::Fmpz& selected_bound,
        RelationFactorBasePlan& relation_factor_base_plan,
        const Order& order,
        const DiagnosticsContext* diagnostics) noexcept {
    flint::Fmpz form_discriminant;
    if (order.degree() != 2 || policy.unit_rank != 0 ||
        ImaginaryQuadraticFormRouteTestSeams::force_generic() ||
        !maximal_imaginary_quadratic_form_order(form_discriminant, order)) {
        return false;
    }
    bool bach_selected = false;
    flint::Fmpz generation_bound;
    {
        SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::class_group,
                            "class_group.grh_factor_base_bound.bound");
        if (!grh_factor_base_bound_with_diagnostics(
                    flint::FmpzRef(generation_bound), order, diagnostics,
                    &bach_selected)) {
            return false;
        }
    }
    RelationFactorBasePlan plan;
    if (!relation_search::build_maximal_imaginary_quadratic_factor_base_plan(
                plan, order, diagnostics, nullptr, &generation_bound) ||
        !plan.imaginary_quadratic_grh_generation) {
        return false;
    }
    relation_factor_base_plan = std::move(plan);
    flint::fmpz_set(flint::FmpzRef(selected_bound),
                    flint::FmpzConstRef(relation_factor_base_plan.working_bound));
    policy.grh_generation_bound.swap(generation_bound);
    policy.grh_generation_basis = bach_selected
            ? ClassGroupGenerationBasis::bach
            : ClassGroupGenerationBasis::bdf;
    policy.factor_base_bound = NativeFactorBaseBoundStrategy::grh;
    policy.factor_base = NativeFactorBaseStrategy::relation_completion;
    policy.relations = NativeRelationStrategy::relation_completion_table;
    policy.units = NativeUnitStrategy::rank_zero;
    policy.continuation = NativeContinuationStrategy::native_target_growth;
    policy.validation = NativeValidationStrategy::shared_exact;
    flint::fmpz_set(flint::FmpzRef(policy.selected_factor_base_bound),
                    flint::FmpzConstRef(selected_bound));
    policy.selected = true;
    return true;
}

bool select_policy(
        ClassUnitExecutionPolicy& policy,
        flint::Fmpz& selected_bound,
        RelationFactorBasePlan& relation_factor_base_plan,
        FactorBase& grh_norm_bounded_base,
        GrhSmallFieldBase& grh_small_field,
        detail::PrimeDecompositionCache& grh_decompositions,
        const Order& order,
        flint::FmpzConstRef requested_bound,
        const ClassGroupComputeOptions& options,
        bool allow_grh_form_route) noexcept {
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
        signature_value.degree() != order.degree()) {
        return false;
    }
    if (order.degree() == 1 && order.is_equation_order()) {
        // The basis of a degree-one equation order is {1}, so its trace
        // matrix is [Tr(1)] = [1] and Order::discriminant returns 1; set it
        // without building that matrix.
        flint::fmpz_one(flint::FmpzRef(discriminant));
    } else if (!order.discriminant(flint::FmpzRef(discriminant)) ||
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
        if (allow_grh_form_route &&
            select_grh_imaginary_quadratic_form_policy(
                    policy, selected_bound, relation_factor_base_plan, order,
                    options.diagnostics)) {
            return true;
        }
        if (!grh_factor_base_bound(
                    selected_bound, order, options.diagnostics,
                    &policy.grh_generation_bound,
                    &policy.grh_generation_basis,
                    &grh_norm_bounded_base, &grh_small_field,
                    &grh_decompositions)) {
            return false;
        }
        policy.factor_base_bound =
                NativeFactorBaseBoundStrategy::grh;
        policy.factor_base = NativeFactorBaseStrategy::norm_bounded;
        // A maximal real quadratic order takes the binary-form relation
        // search (docs/specs/real-quadratic-forms.md Section 8); the units
        // and the continuation stay as on the LLL route.  An order on which
        // the route is certain to decline takes the LLL route directly, as
        // the decline would (decision Q-U3 a, Section 12.1), and that route
        // then takes over the norm-bounded base built above instead of
        // rebuilding it after the decline.  The route first runs in the
        // first attempt, on the norm-bounded base at that attempt's bound:
        // the small-field bound when that base is selected, else the
        // selected bound.  Its decline there switches the rest of the
        // transaction, fallback and retry included, to the LLL route.
        // The test seam grh_small_field_attempt_skipped() is excluded:
        // under it the route first runs in the fallback at the selected
        // bound, and this predicate may then choose LLL where the route
        // would have run.
        const flint::Fmpz& first_attempt_bound =
                grh_small_field.selected ? grh_small_field.bound
                                         : selected_bound;
        policy.relations =
                options.max_candidates > 0 && options.max_relations > 0 &&
                        !ComputeTestSeams::
                                real_quadratic_form_route_disabled() &&
                        real_quadratic_form_route_eligible(order) &&
                        !quadratic_subfactor_base_declines_at_bound(
                                flint::FmpzConstRef(discriminant),
                                flint::FmpzConstRef(first_attempt_bound))
                ? NativeRelationStrategy::real_quadratic_forms
                : NativeRelationStrategy::lll;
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
        // A field of quadratic backend kind (x^2 - d) takes the form
        // backend's plan as before, and its failure fails the policy, except
        // that the plan declines when |D| >= 2^17 and its compact base stops
        // short of a generation bound whose base fits the relation module
        // limit (kImaginaryQuadraticFormLiftMaxBits); the field then keeps
        // the generic plan.  Any other imaginary quadratic field takes the
        // form plan when the order passes the backend's order-based test,
        // and otherwise, or when that plan declines (its compact base stops
        // short of the generation bound), keeps today's generic plan.
        const bool radicand_backend =
                order.parent()->backend_kind() ==
                NumberFieldBackendKind::quadratic;
        flint::Fmpz form_discriminant;
        const bool specialized_imaginary_quadratic =
                order.degree() == 2 && policy.unit_rank == 0 &&
                (radicand_backend ||
                 maximal_imaginary_quadratic_form_order(form_discriminant,
                                                        order));
        bool form_plan_declined = false;
        bool plan_built = specialized_imaginary_quadratic &&
                relation_search::
                        build_maximal_imaginary_quadratic_factor_base_plan(
                                relation_factor_base_plan, order,
                                options.diagnostics, &form_plan_declined);
        if (!plan_built &&
            (!specialized_imaginary_quadratic || !radicand_backend ||
             form_plan_declined)) {
            relation_factor_base_plan = RelationFactorBasePlan{};
            plan_built = relation_search::build_relation_factor_base_plan(
                    relation_factor_base_plan, order, options.diagnostics);
        }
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
        GrhSmallFieldBase* small_field,
        detail::PrimeDecompositionCache* shared_decompositions) noexcept {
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
    detail::PrimeDecompositionCache local_decompositions;
    detail::PrimeDecompositionCache& decompositions =
            shared_decompositions != nullptr ? *shared_decompositions
                                             : local_decompositions;
    const bool small_field_wanted = small_field != nullptr &&
            order.degree() >= 2 && order.degree() <= kGrhSmallFieldMaxDegree &&
            !ComputeTestSeams::grh_small_field_disabled();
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
        if (small_field_wanted && !first_probe) {
            // A later probe on the small-field path only counts its base:
            // the count is the length of the base the build below would
            // give, through the same cache, so the size test, the
            // small-field selection and fallback_base_length are those of
            // the built base, and a failed residue-degree check fails here
            // as the build would.  The B_min base is built only when the
            // small-field base is not selected; otherwise the transaction
            // builds it if the attempt falls back.  (The first probe is
            // still built: at more than kMinimumFactorBaseSize prime ideals
            // the small-field bound, at least the GRH bound, is not below
            // B_min, so the base is needed, and at fewer it may become the
            // small-field base.)
            slong count = 0;
            bool positive_residue_degrees = false;
            if (!detail::FactorBaseBlockAccess::
                        count_prime_ideal_norm_bounded_cached(
                                count, positive_residue_degrees, order,
                                flint::FmpzConstRef(out), decompositions,
                                diagnostics) ||
                !positive_residue_degrees) {
                return false;
            }
            if (count <= kMinimumFactorBaseSize) {
                flint::fmpz_mul_2exp(flint::FmpzRef(out),
                                     flint::FmpzConstRef(out), UWORD(1));
                continue;
            }
            if (!select_small_field_base(*small_field, order, count,
                                         grh_bound_base,
                                         flint::FmpzConstRef(grh_bound),
                                         flint::FmpzConstRef(out),
                                         decompositions, diagnostics)) {
                small_field->selected = false;
            }
            if (!small_field->selected && norm_bounded_base != nullptr) {
                FactorBase minimum_base;
                if (!build_checked_norm_bounded_base(
                            minimum_base, order, flint::FmpzConstRef(out),
                            decompositions, diagnostics)) {
                    return false;
                }
                norm_bounded_base->swap(minimum_base);
            }
            return true;
        }
        FactorBase probe(order);
        if (!build_checked_norm_bounded_base(probe, order,
                                             flint::FmpzConstRef(out),
                                             decompositions, diagnostics)) {
            return false;
        }
        if (probe.length() > kMinimumFactorBaseSize) {
            if (small_field_wanted &&
                !select_small_field_base(*small_field, order,
                                         probe.length(), grh_bound_base,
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

bool grh_small_field_early_rank_stall(
        ClassUnitTransactionContext* context,
        const Order& order,
        const DiagnosticsContext* diagnostics) noexcept {
    if (context == nullptr ||
        context->grh_small_field_early_stall_images == nullptr) {
        return false;
    }
    if (context->grh_small_field_unready_extractions < WORD_MAX) {
        ++context->grh_small_field_unready_extractions;
    }
    if (context->grh_small_field_unready_extractions <
        kGrhSmallFieldEarlyStallExtractions) {
        return false;
    }
    CyclotomicGaloisImages& images =
            *context->grh_small_field_early_stall_images;
    context->grh_small_field_early_stall_images = nullptr;
    context->grh_small_field_images_prepared = true;
    context->grh_small_field_images_ready =
            prepare_field_automorphism_images(images, order) &&
            images.available;
    if (!context->grh_small_field_images_ready) {
        return false;
    }
    context->grh_small_field_rank_stalled = true;
    SILEX_PROFILE_EVENT(diagnostics, DiagnosticsModule::class_group,
                        "class_unit.grh_small_field_early_rank_stall");
    ComputeTestSeams::count_grh_small_field_early_rank_stall();
    SILEX_LOG(diagnostics, DiagnosticsModule::class_group, LogLevel::detail,
              "grh small-field factor base still below full unit rank "
              "after the extraction limit; stopping for the Galois-image "
              "retry");
    return true;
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

bool ClassUnitTransactionAccess::proven_run(
        const ClassGroupContext& context) noexcept {
    const ClassUnitTransactionContext* const run_context =
            context.class_unit_transaction_context_;
    return run_context != nullptr &&
           run_context->requested_certification == CertificationMode::proven;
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

slong grh_small_field_relation_budget(slong base_length,
                                      slong fallback_base_length,
                                      slong unit_rank) noexcept {
    const slong reference_count = 2 * base_length + 2 * (unit_rank + 1) +
            relation_search::kRelationSurplus;
    return reference_count > fallback_base_length ? reference_count
                                                  : fallback_base_length;
}

slong grh_small_field_candidate_budget(slong relation_budget) noexcept {
    if (relation_budget > WORD_MAX / kGrhSmallFieldCandidatesPerRelation) {
        return WORD_MAX;
    }
    return kGrhSmallFieldCandidatesPerRelation * relation_budget;
}

slong grh_small_field_rank_neutral_relation_limit(
        slong relation_budget) noexcept {
    if (relation_budget <= 0) {
        return 0;
    }
    if (relation_budget >
        WORD_MAX / kGrhSmallFieldRankNeutralRelationsPerRelation) {
        return WORD_MAX;
    }
    return kGrhSmallFieldRankNeutralRelationsPerRelation * relation_budget;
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

// The early rank stall of a grh small-field first attempt
// (grh_small_field_early_rank_stall): `early_stall_images` is the storage
// passed in (nullptr: no early stall), the rest is read back after the run.
struct SmallFieldAttemptStall {
    CyclotomicGaloisImages* early_stall_images = nullptr;
    bool rank_stalled = false;
    bool images_prepared = false;
    bool images_ready = false;
};

// One class/unit computation at `bound` on fresh candidates.  `base`, when
// defined, is the norm-bounded base built at `bound` while selecting it and
// is taken over by the strict search-base build.  The proven generation
// requirement kept in `requirement`, when computed, seeds the run context.
// `grh_small_field_attempt` marks the run context of the attempt on the
// small-field base (ClassUnitTransactionContext::grh_small_field_attempt).
// `galois_images`, when given, is the automorphism data of the Galois-image
// retry (ClassUnitTransactionContext::grh_small_field_galois_images).
// `proven_prepass_images`, when given, is the automorphism storage of a
// proven degree-4 order for the relation-completion prepass
// (ClassUnitTransactionContext::proven_prepass_galois_images).
// `stall`, when given, seeds the run context's early-stall storage
// (ClassUnitTransactionContext::grh_small_field_early_stall_images) and
// receives whether the attempt stopped as rank-stalled
// (grh_small_field_rank_stalled) and whether, and with what result, it
// prepared the automorphism data there.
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
        ClassUnitTransactionReport& audit,
        bool grh_small_field_attempt,
        CyclotomicGaloisImages* galois_images = nullptr,
        SmallFieldAttemptStall* stall = nullptr,
        CyclotomicGaloisImages* proven_prepass_images = nullptr) noexcept {
    ClassGroupContext candidate_class_group;
    OrderUnitGroup candidate_units;
    ClassUnitTransactionContext transaction_context{
            audit, relation_factor_base_plan, {}, {}, false};
    transaction_context.requested_certification =
            options.requested_certification;
    transaction_context.grh_small_field_attempt = grh_small_field_attempt;
    if (grh_small_field_attempt) {
        const slong limit_override = ComputeTestSeams::
                grh_small_field_rank_neutral_relation_limit_override();
        transaction_context.grh_small_field_rank_neutral_relation_limit =
                limit_override >= 0
                ? limit_override
                : grh_small_field_rank_neutral_relation_limit(
                          options.max_relations);
    }
    transaction_context.grh_small_field_galois_images = galois_images;
    transaction_context.proven_prepass_galois_images = proven_prepass_images;
    if (stall != nullptr) {
        transaction_context.grh_small_field_early_stall_images =
                stall->early_stall_images;
    }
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
    if (stall != nullptr) {
        stall->rank_stalled = transaction_context.grh_small_field_rank_stalled;
        stall->images_prepared =
                transaction_context.grh_small_field_images_prepared;
        stall->images_ready = transaction_context.grh_small_field_images_ready;
        if (stall->early_stall_images != nullptr) {
            ComputeTestSeams::record_grh_small_field_unready_extractions(
                    transaction_context.grh_small_field_unready_extractions);
        }
    }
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

// The audit of a published class/unit pair: its labels and proof states,
// and the publication and total times.
bool record_published_pair(
        ClassUnitTransactionReport& audit,
        const ClassGroupContext& class_group,
        const OrderUnitGroup& units,
        const Order& order,
        const ClassGroupComputeOptions& options,
        std::chrono::steady_clock::time_point total_start) noexcept {
    audit.class_group_certification = class_group.certification_status();
    audit.unit_group_certification = units.certification_status();
    audit.unit_proof_status = class_group.unit_proof_status();
    audit.regulator_proof_status = class_group.regulator_proof_status();
    audit.final_result_published = true;
    // Diagnostic only, after the pair is published: on a cyclotomic maximal
    // order, the exact relative class number h^- divides the published class
    // number.  It reads both objects and changes no result or label.
    SILEX_DEBUG_CHECK(
            options.diagnostics, DiagnosticsModule::class_group,
            DebugLevel::expensive,
            "cyclotomic relative class number divides the class number",
            cyclotomic_class_number_diagnostic_holds(class_group, order));
    (void) order;
    audit.record_timing(ClassUnitStage::final_result_publication, 0.0);
    audit.record_timing(ClassUnitStage::total,
                        elapsed_milliseconds(total_start));
    return true;
}

// Whether a request on a degree-one order takes the degree-one shortcut
// (ClassGroupCertificationAccess::publish_degree_one_pair) in place of the
// exact route.  The shortcut publishes the pair the exact route publishes,
// so it is taken only on requests that route publishes; on every other
// request the exact route runs as before, with its failure and its failure
// reason.  Those are the requests the route's own argument checks accept
// (a positive precision; ClassGroupContext::compute_relation_candidate_ for
// the saturation options) with no relation-search budget (both at WORD_MAX:
// a finite budget can end the route's coordinate search before it reaches
// every prime of the base, for example max_candidates 2 at bound 2), and a
// factor-base bound of at least 2 (FactorBase::build refuses a smaller
// one) and at most kRelationModuleMaxColumns, so the base, of at most that
// many primes, stays within the relation module's size limit, on a field
// whose defining polynomial is monic integral: decompose_prime refuses any
// other (decompose_prime_route), so the route's factor-base build fails on
// it at every bound, for example on 2x + 1, 3x - 7 and 2x.
bool degree_one_shortcut_applies(const Order& order,
                                 flint::FmpzConstRef factor_base_bound,
                                 const ClassGroupComputeOptions& options,
                                 slong precision) noexcept {
    if (order.degree() != 1 || order.parent() == nullptr) {
        return false;
    }
    // A degree-one polynomial in FLINT's canonical form is monic integral
    // exactly when its denominator and its leading numerator coefficient
    // are 1.
    const fmpq_poly_struct* defining_polynomial =
            order.parent()->raw_flint_field()->pol;
    return fmpq_poly_degree(defining_polynomial) == 1 &&
           fmpz_is_one(fmpq_poly_denref(defining_polynomial)) != 0 &&
           fmpz_is_one(fmpq_poly_numref(defining_polynomial) + 1) != 0 &&
           precision > 0 &&
           options.max_candidates == WORD_MAX &&
           options.max_relations == WORD_MAX &&
           (options.relation_saturation_aux_prime_bound == 0 ||
            options.relation_saturation_aux_prime_bound >= 2) &&
           options.relation_saturation_max_appends_per_ell >= 0 &&
           fmpz_cmp_ui(factor_base_bound.raw(), 2) >= 0 &&
           fmpz_cmp_ui(factor_base_bound.raw(),
                       static_cast<ulong>(kRelationModuleMaxColumns)) <= 0;
}

// compute_class_unit_transaction; `allow_grh_form_route` false keeps a grh
// request off the imaginary quadratic form route (its run-time fallback).
bool compute_class_unit_transaction_impl(
        OrderUnitGroup& units,
        ClassGroupContext& class_group,
        const Order& order,
        flint::FmpzConstRef factor_base_bound,
        const ClassGroupComputeOptions& options,
        slong precision,
        ClassUnitTransactionReport& audit,
        bool allow_grh_form_route) noexcept {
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
    // The decompositions of the grh probes, kept so that a fallback from the
    // small-field attempt builds the minimum-size base without decomposing
    // a prime again.
    PrimeDecompositionCache grh_decompositions;
    const auto factor_base_bound_start =
            std::chrono::steady_clock::now();
    if (!select_policy(
                audit.policy, transaction_factor_base_bound,
                relation_factor_base_plan, grh_norm_bounded_base,
                grh_small_field, grh_decompositions, order, factor_base_bound,
                transaction_options, allow_grh_form_route)) {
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
    // Degree one: the class group and units of Z are known in closed form
    // (reference buch2.c Buchall_deg1), so the pair is published directly,
    // without the relation search, the unit computation or the
    // certification of the exact route.  A failure, which leaves both
    // outputs unchanged, runs that route as before.
    if (degree_one_shortcut_applies(order, factor_base_bound, options,
                                    precision)) {
        SILEX_PROFILE_EVENT(options.diagnostics,
                            DiagnosticsModule::class_group,
                            "class_unit.degree_one_shortcut");
        if (ClassGroupCertificationAccess::publish_degree_one_pair(
                    class_group, units, order, factor_base_bound,
                    options.requested_certification, options.diagnostics)) {
            return record_published_pair(audit, class_group, units, order,
                                         options, total_start);
        }
    }
    // Only the deferred build of the minimum-size base below reads the
    // probes' decompositions, and only when the small-field base was
    // selected and the minimum-size base was left unbuilt.  Otherwise
    // release them now rather than hold them for the whole transaction.
    if (!grh_small_field.selected || grh_norm_bounded_base.is_defined()) {
        grh_decompositions = PrimeDecompositionCache{};
    }

    // A `grh` request runs on the plan only on the imaginary quadratic form
    // route (select_grh_imaginary_quadratic_form_policy).
    RelationFactorBasePlan* const run_plan =
            options.requested_certification == CertificationMode::proven ||
                    relation_factor_base_plan
                            .imaginary_quadratic_grh_generation
            ? &relation_factor_base_plan
            : nullptr;
    ClassUnitAttemptOutcome outcome = ClassUnitAttemptOutcome::published;
    if (grh_small_field.selected) {
        // First attempt on the small-field base (GrhSmallFieldBase) under a
        // relation budget (grh_small_field_relation_budget: the reference's
        // small-norm relation count for the small base, and at least as
        // many relations as the minimum-size base has prime ideals) and a
        // per-slice candidate budget (grh_small_field_candidate_budget),
        // each lowered to the caller's cap when that is smaller.  Any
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
        const slong relation_budget = grh_small_field_relation_budget(
                grh_small_field.base.length(),
                grh_small_field.fallback_base_length,
                audit.policy.unit_rank);
        if (relation_budget < small_field_options.max_relations) {
            small_field_options.max_relations = relation_budget;
        }
        const slong candidate_budget =
                grh_small_field_candidate_budget(relation_budget);
        if (candidate_budget < small_field_options.max_candidates) {
            small_field_options.max_candidates = candidate_budget;
        }
        // Whether the small-field base is stable under every field
        // automorphism (every rational-prime block complete; see
        // factor_base_rational_prime_blocks_complete), read here because the
        // attempt takes the base over.  The attempt's relation search runs on
        // the norm-bounded base at the same bound, so this is the base the
        // Galois-image step of the retry below checks.  A failed check
        // leaves it false: no retry, and the fallback runs as before.
        bool small_field_base_stable = false;
        if (!factor_base_rational_prime_blocks_complete(
                    small_field_base_stable, grh_small_field.base)) {
            small_field_base_stable = false;
        }
        // Early rank stall.  Where the retry below could run (stable base,
        // degree at least kSmallFieldGaloisImageMinDegree), the attempt
        // stops as rank-stalled after kGrhSmallFieldEarlyStallExtractions
        // unit extractions that leave the unit group below full rank,
        // provided the field has automorphisms; it prepares the
        // automorphism data into `galois_images` for that check, and the
        // retry uses that data rather than preparing it again
        // (grh_small_field_early_rank_stall).  Without the stop such an
        // attempt kept extending its relations up to the relation budget,
        // repeating the extraction on a growing relation set; on
        // simplest_quartic_t10 that was more than half of the transaction's
        // instructions before the retry published.
        //
        // Why the stop changes no published value, only which existing route
        // publishes it.  (1) The stopped attempt ends exactly like the two
        // relation-search stall exits of compute_with_relation_class_group_
        // with a unit group below full rank: the call fails with
        // grh_small_field_rank_stalled set, and run_class_unit_attempt
        // discards its candidates without touching `units` or
        // `class_group`.  (2) The stop requires automorphisms found, and
        // the storage is handed in only on a stable base of degree at least
        // kSmallFieldGaloisImageMinDegree, so every condition of the retry
        // below holds and the retry runs; the audit fields the stall exits
        // would have written are reset before it.  If the retry does not
        // publish, the fallback to the minimum-size base runs as after any
        // failed first attempt, and its outcome is the outcome of a
        // transaction without the small-field attempt.  (3) Each of these
        // routes publishes only through the same grh validation
        // (compute_with_relation_class_group_, validate_candidate) on fresh
        // candidates; the stop adds no acceptance and skips none.  A
        // validated grh result is the class group and unit group of the
        // order under GRH, so the class number, the group structure, the
        // unit rank and the regulator it publishes do not depend on the
        // route (the radius of the regulator enclosure may, as it depends
        // on the units found).  The class generators and fundamental units
        // are representatives and may differ between routes, all equally
        // valid.  The only risk is an attempt that would have reached full
        // rank and published after K or more below-rank extractions: it
        // now pays the retry, and possibly the fallback, and if both of
        // those fail the transaction reports the fallback's failure, that
        // is, the outcome of a transaction without the small-field attempt,
        // where the old code would have published.  On the degree
        // 4 to 8 grh corpus rows measured, the longest such run on an
        // attempt that publishes is 5, one below K
        // (kGrhSmallFieldEarlyStallExtractions).
        CyclotomicGaloisImages galois_images;
        SmallFieldAttemptStall stall;
        // Direct retry.  Where the retry below could run, a field that has
        // automorphisms but is not normal skips the first attempt and runs
        // the retry at once, with the automorphism data prepared here.  The
        // check is the order bound of prepare_field_automorphism_images over
        // its first kGrhSmallFieldDirectRetryBoundPrimes tested primes
        // (field_automorphism_order_bound_prefix): a prefix bound B' with
        // 1 < B' < n shows that K is not normal, and the automorphism data
        // is then prepared and the skip taken if it finds an automorphism.
        // B' is a multiple of the full bound B and of |Aut(K)|, B' <= n, so
        // the skip fires only where 1 < B < n and an automorphism is found,
        // never more often, and never on a normal field, where B' = n.
        // A prefix that leaves B' = n declines: such a field takes the first
        // attempt as before.  The prefix length is a Silex cost limit, not
        // the reference's: the check runs on every transaction that can take
        // the retry, most of them on normal fields, where it tests all its
        // primes.  Why skipping changes no published value: the retry is the
        // route a first attempt that stalls below full unit rank takes, the
        // same fresh attempt on the same base and budgets, publishing only
        // through the same grh validation, and its failure falls back to the
        // minimum-size base as before (see the early rank stall above).
        // That holds for a field whose first attempt would have stalled.
        // For one whose first attempt would have published, the class
        // number, group structure, unit rank, regulator and grh label are
        // still route-independent, but the class generators, fundamental
        // units and regulator radius may differ, and the transaction can
        // fail where the first attempt would have published, as for the
        // early rank stall above.  The cost: such an attempt now pays for
        // the images.  On the degree 4 to 6 grh corpus rows the skip
        // fires only on x^4 - 7, whose first attempt stalls and is
        // discarded; with the full bound it would also fire on x^4 - 5,
        // which publishes from its first attempt and was 8% slower in
        // callgrind instructions through the retry, with the same output.
        bool direct_retry = false;
        bool images_checked = false;
        bool images_found = false;
        if (small_field_base_stable &&
            order.degree() >= kSmallFieldGaloisImageMinDegree) {
            stall.early_stall_images = &galois_images;
            slong prefix_bound = 1;
            if (!ComputeTestSeams::grh_small_field_attempt_skipped() &&
                !ComputeTestSeams::grh_small_field_direct_retry_disabled() &&
                field_automorphism_order_bound_prefix(
                        prefix_bound, order,
                        kGrhSmallFieldDirectRetryBoundPrimes) &&
                prefix_bound > 1 && prefix_bound < order.degree()) {
                images_checked = true;
                images_found =
                        prepare_field_automorphism_images(galois_images,
                                                          order) &&
                        galois_images.available;
                direct_retry = images_found;
                stall.early_stall_images = nullptr;
            }
        }
        if (direct_retry) {
            SILEX_PROFILE_EVENT(
                    options.diagnostics, DiagnosticsModule::class_group,
                    "class_unit.grh_small_field_direct_galois_image_retry");
            ComputeTestSeams::count_grh_small_field_direct_galois_image_retry();
            outcome = ClassUnitAttemptOutcome::computation_failed;
            stall.rank_stalled = true;
            stall.images_prepared = true;
            stall.images_ready = true;
        } else if (ComputeTestSeams::grh_small_field_attempt_skipped()) {
            outcome = ClassUnitAttemptOutcome::computation_failed;
        } else {
            outcome = run_class_unit_attempt(
                    units, class_group, order, grh_small_field.bound,
                    grh_small_field.base, grh_small_field,
                    small_field_options, run_plan, precision, audit, true,
                    nullptr, &stall);
            // The direct-retry check found no automorphism: the attempt ran
            // without the early stall, which needs one, and the retry below
            // reuses that answer rather than preparing the data again.
            if (images_checked && !stall.images_prepared) {
                stall.images_prepared = true;
                stall.images_ready = images_found;
            }
        }
        // Galois-image retry.  When the attempt stalled with a unit group of
        // less than full rank on a field of degree at least
        // kSmallFieldGaloisImageMinDegree that has automorphisms (found by
        // prepare_field_automorphism_images), the attempt runs once more on
        // the same base and budgets with the Galois images of its relations
        // added (relation_candidate.cpp, the Galois-image step under the
        // capped rule), before the fallback below.  The images are the
        // reference's add_rel (buch2.c 2.17.3:2380-2410), which adds the
        // images of every relation on a field with automorphisms; reference
        // v0.38.6 Clgp.jl:_class_unit_group, whose grh loop Silex
        // follows, adds them only on request (use_aut = false by default,
        // line 179; class_group passes is_automorphisms_known, line 395).
        // Silex keeps the first attempt without them (except at degree
        // kCappedFieldAutomorphismImageMinDegree and up on a field whose
        // automorphisms the finder supplies, where the capped gate adds
        // them on the first attempt) and adds them otherwise only
        // where the attempt would otherwise be discarded for want of unit
        // rank, or, on a field the direct-retry check above finds not
        // normal with automorphisms, in place of the first attempt: run on
        // every first attempt they made rows that publish without them up
        // to 24% slower in callgrind instructions.  The
        // retry is a fresh attempt; only its outcome is kept.  It runs only
        // on a base stable under the automorphisms: on any other base the
        // Galois-image step adds no image (relation_candidate.cpp,
        // add_cyclotomic_galois_image_relations), so the retry would repeat
        // the first attempt and stall again.
        // The automorphism data is prepared here unless the direct-retry
        // check or the attempt already prepared it (the early rank stall
        // above), in which case that result is reused.
        if (outcome != ClassUnitAttemptOutcome::published &&
            stall.rank_stalled && small_field_base_stable &&
            order.degree() >= kSmallFieldGaloisImageMinDegree) {
            const bool images_ready = stall.images_prepared
                    ? stall.images_ready
                    : prepare_field_automorphism_images(galois_images,
                                                        order) &&
                            galois_images.available;
            if (images_ready) {
                SILEX_PROFILE_EVENT(
                        options.diagnostics, DiagnosticsModule::class_group,
                        "class_unit.grh_small_field_galois_image_retry");
                ComputeTestSeams::count_grh_small_field_galois_image_retry();
                SILEX_LOG(options.diagnostics, DiagnosticsModule::class_group,
                          LogLevel::detail,
                          "grh small-field factor base stalled below full "
                          "unit rank; retrying it with Galois images");
                audit.factor_base_honesty_failure =
                        FactorBaseHonestyFailure{};
                audit.last_validation_outcome = nullptr;
                audit.factor_base_size_limit_exceeded = false;
                audit.relation_search_budget_cap =
                        RelationSearchBudgetCap::none;
                outcome = run_class_unit_attempt(
                        units, class_group, order, grh_small_field.bound,
                        grh_small_field.base, grh_small_field,
                        small_field_options, run_plan, precision, audit,
                        true, &galois_images, nullptr);
            }
        }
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
            // grh_factor_base_bound left the minimum-size base unbuilt
            // because the small-field base was selected; build it now, from
            // the probes' decompositions, as the base the probes would have
            // handed out.  Should the build fail, the base stays undefined
            // and the run below builds its own norm-bounded base at the same
            // bound, as for any transaction without a probe base.
            if (!grh_norm_bounded_base.is_defined()) {
                ComputeTestSeams::count_grh_minimum_base_deferred_build();
                FactorBase minimum_base;
                if (build_checked_norm_bounded_base(
                            minimum_base, order,
                            flint::FmpzConstRef(transaction_factor_base_bound),
                            grh_decompositions, options.diagnostics)) {
                    grh_norm_bounded_base.swap(minimum_base);
                }
                grh_decompositions = PrimeDecompositionCache{};
            }
        }
    }
    if (!grh_small_field.selected ||
        outcome != ClassUnitAttemptOutcome::published) {
        // A proven request on a field of degree kProvenGaloisImageDegree
        // gives the relation-completion prepass storage for the field
        // automorphisms, which it finds and uses only after its finish
        // checks stall (kProvenGaloisImageStallStart; reference buch2.c
        // 2.17.3: trim_list and the Galois images of add_rel); only the
        // relation set changes.
        CyclotomicGaloisImages proven_galois_images;
        CyclotomicGaloisImages* proven_images = nullptr;
        if (options.requested_certification == CertificationMode::proven &&
            order.degree() == kProvenGaloisImageDegree) {
            proven_images = &proven_galois_images;
        }
        outcome = run_class_unit_attempt(
                units, class_group, order, transaction_factor_base_bound,
                grh_norm_bounded_base, grh_small_field, transaction_options,
                run_plan, precision, audit, false, nullptr, nullptr,
                proven_images);
    }
    // The imaginary quadratic form route of a grh request (C3 of
    // docs/specs/field-families.md) that fails at run time falls back to
    // today's grh route, the LLL policy select_policy chooses without it,
    // for both backend kinds, so every grh request that publishes without
    // the form route still publishes.  The failed attempt published nothing
    // (run_class_unit_attempt touches neither output unless it publishes),
    // and the fallback is a fresh transaction: policy, bound, bases and
    // report from scratch, with the failed attempt's time added to the
    // total.  It adds no failure reason: the request fails only as the grh
    // LLL route fails.
    if (outcome != ClassUnitAttemptOutcome::published &&
        relation_factor_base_plan.imaginary_quadratic_grh_generation) {
        SILEX_PROFILE_EVENT(options.diagnostics,
                            DiagnosticsModule::class_group,
                            "class_unit.imaginary_quadratic_grh_form_fallback");
        ImaginaryQuadraticFormRouteTestSeams::count_fallback();
        SILEX_LOG(options.diagnostics, DiagnosticsModule::class_group,
                  LogLevel::detail,
                  "grh imaginary quadratic form route did not complete; "
                  "rerunning on the grh LLL route");
        const double failed_attempt_ms = elapsed_milliseconds(total_start);
        const bool published = compute_class_unit_transaction_impl(
                units, class_group, order, factor_base_bound, options,
                precision, audit, false);
        audit.record_timing(ClassUnitStage::total, failed_attempt_ms);
        return published;
    }
    // A family route that fails at run time falls back to the generic route
    // within the same request (docs/specs/field-families.md, F1 a): the
    // imaginary quadratic form route of a field whose backend kind is not
    // quadratic.  The failed attempt's candidates were discarded
    // (run_class_unit_attempt touches neither output unless it publishes),
    // and the generic plan, its bound and a fresh attempt run from scratch,
    // so publication stays atomic.  A field of quadratic backend kind keeps
    // today's failure semantics: its form route failing fails the request.
    if (outcome != ClassUnitAttemptOutcome::published &&
        relation_factor_base_plan.maximal_imaginary_quadratic_form_route &&
        order.parent()->backend_kind() != NumberFieldBackendKind::quadratic) {
        SILEX_PROFILE_EVENT(options.diagnostics,
                            DiagnosticsModule::class_group,
                            "class_unit.imaginary_quadratic_family_fallback");
        ImaginaryQuadraticFormRouteTestSeams::count_fallback();
        SILEX_LOG(options.diagnostics, DiagnosticsModule::class_group,
                  LogLevel::detail,
                  "imaginary quadratic form route did not complete; "
                  "rerunning on the generic route");
        relation_factor_base_plan = RelationFactorBasePlan{};
        if (relation_search::build_relation_factor_base_plan(
                    relation_factor_base_plan, order, options.diagnostics)) {
            flint::fmpz_set(flint::FmpzRef(transaction_factor_base_bound),
                            flint::FmpzConstRef(
                                    relation_factor_base_plan.working_bound));
            flint::fmpz_set(
                    flint::FmpzRef(audit.policy.selected_factor_base_bound),
                    flint::FmpzConstRef(transaction_factor_base_bound));
            audit.factor_base_honesty_failure = FactorBaseHonestyFailure{};
            audit.last_validation_outcome = nullptr;
            audit.factor_base_size_limit_exceeded = false;
            audit.relation_search_budget_cap = RelationSearchBudgetCap::none;
            outcome = run_class_unit_attempt(
                    units, class_group, order, transaction_factor_base_bound,
                    grh_norm_bounded_base, grh_small_field,
                    transaction_options, run_plan, precision, audit, false);
        }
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

    return record_published_pair(audit, class_group, units, order, options,
                                 total_start);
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
    return compute_class_unit_transaction_impl(units, class_group, order,
                                               factor_base_bound, options,
                                               precision, audit, true);
}

}  // namespace silex::detail
