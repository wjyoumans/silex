#include <silex/class_group.hpp>

#include <silex/embedding.hpp>
#include <silex/order_element.hpp>
#include <silex/unit.hpp>
#include <silex/zeta.hpp>

#include "class_group_internal.hpp"
#include "ideal_t2_enumeration_internal.hpp"
#include "relation_search_driver_internal.hpp"
#include "relation_completion_scheduler_internal.hpp"
#include "../order_unit/class_unit_transaction_internal.hpp"
#include "../order_unit/order_unit_internal.hpp"
#include "../zeta/zeta_internal.hpp"

#include <silex/archimedean.hpp>
#include <silex/flint/nmod_mat.hpp>
#include <silex/signature.hpp>

#include <cstdio>
#include <utility>
#include <vector>

namespace silex::detail::relation_search {

constexpr slong kAnalyticFinishMaxPrecision = 40960;
constexpr slong kPrecisionRestartPeriod = 8;

enum class AnalyticQuotientDecision {
    finished,
    relation_defect,
    precision_inconclusive
};

static AnalyticFinishDecision request_analytic_extra_relations(
        RelationSearchControlState& route_state,
        bool& goal_reached,
        slong need,
        bool full_rank_finish_request,
        const DiagnosticsContext* diagnostics,
        const char* message) noexcept {
#if !defined(SILEX_ENABLE_LOGGING) || !SILEX_ENABLE_LOGGING
    (void)message;
#endif
    if (need <= 0) {
        need = 1;
    }
    goal_reached = false;
    ++route_state.analytic_extra_relation_requests;
    activate_finish_unit_log_rotation(route_state);
    route_state.finish_full_rank_relation_active = full_rank_finish_request;
    update_relation_need(route_state.completion, need);
    SILEX_LOG(diagnostics, DiagnosticsModule::class_group, LogLevel::detail,
              message);
    return AnalyticFinishDecision::analytic_needs_more_relations;
}

static slong next_finish_precision(slong precision) noexcept {
    if (precision <= 0) {
        return kAnalyticFinishInitialPrecision;
    }
    if (precision < 1280) {
        return precision <= kAnalyticFinishMaxPrecision / 2
                ? 2 * precision
                : kAnalyticFinishMaxPrecision;
    }
    if (precision <= kAnalyticFinishMaxPrecision / 3) {
        return 3 * precision / 2;
    }
    return kAnalyticFinishMaxPrecision;
}

static bool increase_analytic_finish_precision(
        RelationSearchControlState& route_state,
        const DiagnosticsContext* diagnostics) noexcept {
    if (route_state.analytic_finish_precision >=
        kAnalyticFinishMaxPrecision) {
        return false;
    }

    route_state.analytic_finish_precision = next_finish_precision(
            route_state.analytic_finish_precision);
    ++route_state.analytic_precision_doublings;
    ++route_state.analytic_precision_inconclusive_count;
    SILEX_LOG(diagnostics, DiagnosticsModule::class_group, LogLevel::detail,
              "analytic finish check increased precision");
    return true;
}

static bool precision_restart_due(
        const RelationSearchControlState& route_state) noexcept {
    return route_state.analytic_precision_doublings > 0 &&
           route_state.analytic_precision_doublings %
                           kPrecisionRestartPeriod ==
                   kPrecisionRestartPeriod - 1;
}

static AnalyticFinishDecision request_factor_base_restart(
        RelationSearchControlState& route_state,
        const DiagnosticsContext* diagnostics) noexcept {
    route_state.bounded_full_factor_base_restart_pending = true;
    route_state.bounded_full_factor_base_restart_allow_past_half = false;
    ++route_state.bounded_full_factor_base_restart_requests;
    SILEX_LOG(diagnostics, DiagnosticsModule::class_group, LogLevel::detail,
              "precision boundary requested factor-base restart");
    return AnalyticFinishDecision::restart_factor_base;
}

static RegulatorPivotFinishAction route_regulator_pivot_outcome(
        RelationSearchControlState& route_state,
        bool& goal_reached,
        RegulatorPivotFinishPath path,
        RegulatorPivotOutcome outcome,
        slong independent_count,
        slong target_rank,
        bool factor_base_restart_available,
        const DiagnosticsContext* diagnostics) noexcept {
    if (outcome == RegulatorPivotOutcome::invalid ||
        independent_count < 0 || target_rank < 0 ||
        independent_count > target_rank) {
        return RegulatorPivotFinishAction::failed;
    }
    if (outcome == RegulatorPivotOutcome::precision_inconclusive) {
        if (factor_base_restart_available &&
            precision_restart_due(route_state)) {
            (void)request_factor_base_restart(route_state, diagnostics);
            return RegulatorPivotFinishAction::restart_factor_base;
        }
        if (!increase_analytic_finish_precision(route_state,
                                                     diagnostics)) {
            return RegulatorPivotFinishAction::failed;
        }
        return RegulatorPivotFinishAction::retry_precision;
    }
    if (independent_count < target_rank) {
        // A certified pivot defect is certify_regulator_multiple's unit-column
        // defect on either live path.  The later bad_check quotient defect is
        // the distinct branch that activates full-rank relation scheduling.
        const bool full_rank_finish_request = false;
        (void)request_analytic_extra_relations(
                route_state, goal_reached, target_rank - independent_count,
                full_rank_finish_request, diagnostics,
                path == RegulatorPivotFinishPath::regulator_product
                        ? "reconstruct_regulator pivot rank defect requested more "
                          "relations"
                        : "certify_regulator_multiple HNF unit-column defect "
                          "requested more relations");
        return RegulatorPivotFinishAction::request_relations;
    }
    return RegulatorPivotFinishAction::proceed;
}

static bool route_control_equal(
        const RelationSearchControlState& left,
        const RelationSearchControlState& right) noexcept {
    return left.completion.need == right.completion.need &&
           left.completion.old_need == right.completion.old_need &&
           left.completion.dependent_trials ==
                   right.completion.dependent_trials &&
           left.completion.subfactor_base_trials ==
                   right.completion.subfactor_base_trials &&
           left.checkpoint_relation_count == right.checkpoint_relation_count &&
           left.done_small == right.done_small &&
           left.small_fail == right.small_fail &&
           left.fail_limit == right.fail_limit &&
           left.candidates_tried == right.candidates_tried &&
           left.accepted_relations == right.accepted_relations &&
           left.checkpoint_extra_relation_requests ==
                   right.checkpoint_extra_relation_requests &&
           left.analytic_extra_relation_requests ==
                   right.analytic_extra_relation_requests &&
           left.analytic_finish_precision == right.analytic_finish_precision &&
           left.analytic_finish_product_precision ==
                   right.analytic_finish_product_precision &&
           left.analytic_precision_doublings ==
                   right.analytic_precision_doublings &&
           left.analytic_precision_inconclusive_count ==
                   right.analytic_precision_inconclusive_count &&
           left.bounded_full_factor_base_restart_requests ==
                   right.bounded_full_factor_base_restart_requests &&
           left.honesty_restart_requests == right.honesty_restart_requests &&
           left.squash_index == right.squash_index &&
           left.finish_unit_log_rotation == right.finish_unit_log_rotation &&
           left.bounded_full_factor_base_restart_pending ==
                   right.bounded_full_factor_base_restart_pending &&
           left.bounded_full_factor_base_restart_allow_past_half ==
                   right.bounded_full_factor_base_restart_allow_past_half &&
           left.finish_unit_log_rotation_active ==
                   right.finish_unit_log_rotation_active &&
           left.finish_full_rank_relation_active ==
                   right.finish_full_rank_relation_active &&
           left.honesty_checked == right.honesty_checked &&
           left.analytic_finish_product_valid ==
                   right.analytic_finish_product_valid &&
           left.analytic_finish_torsion_valid ==
                   right.analytic_finish_torsion_valid;
}

RegulatorPivotFinishTestResult
RegulatorPivotFinishTestEntry::finish(
        RegulatorPivotFinishPath path,
        RegulatorPivotOutcome outcome,
        slong independent_count,
        slong target_rank,
        bool factor_base_restart_available,
        slong analytic_finish_precision,
        slong analytic_precision_doublings) noexcept {
    RelationSearchControlState route_state;
    route_state.completion.need = 17;
    route_state.completion.old_need = 19;
    route_state.completion.dependent_trials = 23;
    route_state.completion.subfactor_base_trials = 29;
    route_state.checkpoint_relation_count = 31;
    route_state.done_small = 37;
    route_state.small_fail = 41;
    route_state.fail_limit = 43;
    route_state.candidates_tried = 47;
    route_state.accepted_relations = 53;
    route_state.checkpoint_extra_relation_requests = 59;
    route_state.analytic_extra_relation_requests = 61;
    route_state.analytic_finish_precision = analytic_finish_precision;
    route_state.analytic_finish_product_precision = 67;
    route_state.analytic_precision_doublings = analytic_precision_doublings;
    route_state.analytic_precision_inconclusive_count = 71;
    route_state.bounded_full_factor_base_restart_requests = 73;
    route_state.honesty_restart_requests = 79;
    route_state.squash_index = 83;
    route_state.finish_unit_log_rotation = 89;
    route_state.bounded_full_factor_base_restart_pending = false;
    route_state.bounded_full_factor_base_restart_allow_past_half = true;
    route_state.finish_unit_log_rotation_active = false;
    route_state.finish_full_rank_relation_active = false;
    route_state.honesty_checked = true;
    route_state.analytic_finish_product_valid = true;
    route_state.analytic_finish_torsion_valid = true;
    const RelationSearchControlState before = std::move(route_state);
    // Reconstruct the move-only state's scalar portion without relying on a
    // copy operation; the testing seam intentionally observes route mutation.
    route_state.completion = before.completion;
    route_state.checkpoint_relation_count = before.checkpoint_relation_count;
    route_state.done_small = before.done_small;
    route_state.small_fail = before.small_fail;
    route_state.fail_limit = before.fail_limit;
    route_state.candidates_tried = before.candidates_tried;
    route_state.accepted_relations = before.accepted_relations;
    route_state.checkpoint_extra_relation_requests =
            before.checkpoint_extra_relation_requests;
    route_state.analytic_extra_relation_requests =
            before.analytic_extra_relation_requests;
    route_state.analytic_finish_precision = before.analytic_finish_precision;
    route_state.analytic_finish_product_precision =
            before.analytic_finish_product_precision;
    route_state.analytic_precision_doublings =
            before.analytic_precision_doublings;
    route_state.analytic_precision_inconclusive_count =
            before.analytic_precision_inconclusive_count;
    route_state.bounded_full_factor_base_restart_requests =
            before.bounded_full_factor_base_restart_requests;
    route_state.honesty_restart_requests = before.honesty_restart_requests;
    route_state.squash_index = before.squash_index;
    route_state.finish_unit_log_rotation = before.finish_unit_log_rotation;
    route_state.bounded_full_factor_base_restart_pending =
            before.bounded_full_factor_base_restart_pending;
    route_state.bounded_full_factor_base_restart_allow_past_half =
            before.bounded_full_factor_base_restart_allow_past_half;
    route_state.finish_unit_log_rotation_active =
            before.finish_unit_log_rotation_active;
    route_state.finish_full_rank_relation_active =
            before.finish_full_rank_relation_active;
    route_state.honesty_checked = before.honesty_checked;
    route_state.analytic_finish_product_valid =
            before.analytic_finish_product_valid;
    route_state.analytic_finish_torsion_valid =
            before.analytic_finish_torsion_valid;
    bool goal_reached = true;

    RegulatorPivotFinishTestResult result;
    result.goal_reached_before = goal_reached;
    result.relation_need_before = before.completion.need;
    result.completion_old_need_before = before.completion.old_need;
    result.completion_dependent_trials_before =
            before.completion.dependent_trials;
    result.completion_subfactor_base_trials_before =
            before.completion.subfactor_base_trials;
    result.analytic_extra_relation_requests_before =
            before.analytic_extra_relation_requests;
    result.analytic_finish_precision_before =
            before.analytic_finish_precision;
    result.analytic_precision_doublings_before =
            before.analytic_precision_doublings;
    result.analytic_precision_inconclusive_before =
            before.analytic_precision_inconclusive_count;
    result.factor_base_restart_requests_before =
            before.bounded_full_factor_base_restart_requests;
    result.factor_base_restart_pending_before =
            before.bounded_full_factor_base_restart_pending;
    result.factor_base_restart_allow_past_half_before =
            before.bounded_full_factor_base_restart_allow_past_half;
    result.finish_unit_log_rotation_before = before.finish_unit_log_rotation;
    result.squash_index_before = before.squash_index;
    result.candidates_tried_before = before.candidates_tried;
    result.accepted_relations_before = before.accepted_relations;
    result.finish_unit_log_rotation_active_before =
            before.finish_unit_log_rotation_active;
    result.finish_full_rank_relation_active_before =
            before.finish_full_rank_relation_active;

    result.action = route_regulator_pivot_outcome(
            route_state, goal_reached, path, outcome, independent_count,
            target_rank, factor_base_restart_available, nullptr);
    result.goal_reached_after = goal_reached;
    result.relation_need_after = route_state.completion.need;
    result.completion_old_need_after = route_state.completion.old_need;
    result.completion_dependent_trials_after =
            route_state.completion.dependent_trials;
    result.completion_subfactor_base_trials_after =
            route_state.completion.subfactor_base_trials;
    result.analytic_extra_relation_requests_after =
            route_state.analytic_extra_relation_requests;
    result.analytic_finish_precision_after =
            route_state.analytic_finish_precision;
    result.analytic_precision_doublings_after =
            route_state.analytic_precision_doublings;
    result.analytic_precision_inconclusive_after =
            route_state.analytic_precision_inconclusive_count;
    result.factor_base_restart_requests_after =
            route_state.bounded_full_factor_base_restart_requests;
    result.factor_base_restart_pending_after =
            route_state.bounded_full_factor_base_restart_pending;
    result.factor_base_restart_allow_past_half_after =
            route_state.bounded_full_factor_base_restart_allow_past_half;
    result.finish_unit_log_rotation_after = route_state.finish_unit_log_rotation;
    result.squash_index_after = route_state.squash_index;
    result.candidates_tried_after = route_state.candidates_tried;
    result.accepted_relations_after = route_state.accepted_relations;
    result.finish_unit_log_rotation_active_after =
            route_state.finish_unit_log_rotation_active;
    result.finish_full_rank_relation_active_after =
            route_state.finish_full_rank_relation_active;
    result.relation_control_state_unchanged =
            before.completion.need == route_state.completion.need &&
            before.completion.old_need == route_state.completion.old_need &&
            before.completion.dependent_trials ==
                    route_state.completion.dependent_trials &&
            before.completion.subfactor_base_trials ==
                    route_state.completion.subfactor_base_trials &&
            before.checkpoint_relation_count ==
                    route_state.checkpoint_relation_count &&
            before.done_small == route_state.done_small &&
            before.small_fail == route_state.small_fail &&
            before.fail_limit == route_state.fail_limit &&
            before.candidates_tried == route_state.candidates_tried &&
            before.accepted_relations == route_state.accepted_relations &&
            before.checkpoint_extra_relation_requests ==
                    route_state.checkpoint_extra_relation_requests &&
            before.analytic_extra_relation_requests ==
                    route_state.analytic_extra_relation_requests &&
            before.honesty_restart_requests ==
                    route_state.honesty_restart_requests &&
            before.squash_index == route_state.squash_index &&
            before.finish_unit_log_rotation == route_state.finish_unit_log_rotation &&
            before.finish_unit_log_rotation_active ==
                    route_state.finish_unit_log_rotation_active &&
            before.finish_full_rank_relation_active ==
                    route_state.finish_full_rank_relation_active &&
            before.honesty_checked == route_state.honesty_checked &&
            before.analytic_finish_product_valid ==
                    route_state.analytic_finish_product_valid &&
            before.analytic_finish_torsion_valid ==
                    route_state.analytic_finish_torsion_valid;
    result.all_control_state_unchanged =
            goal_reached && route_control_equal(before, route_state);
    return result;
}

static AnalyticQuotientDecision bad_check_quotient(flint::ArbConstRef quotient,
                                             slong precision) noexcept {
    if (precision <= 0 || !flint::arb_is_finite(quotient) ||
        !flint::arb_is_positive(quotient)) {
        return AnalyticQuotientDecision::precision_inconclusive;
    }

    flint::Fmpq low_q;
    flint::Fmpq high_q;
    flint::fmpq_set_si(low_q, 3, 4);
    flint::fmpq_set_si(high_q, 13, 10);
    flint::Arb low;
    flint::Arb high;
    flint::arb_set_fmpq(low, low_q, precision);
    flint::arb_set_fmpq(high, high_q, precision);
    flint::Arb value;
    flint::arb_set(flint::ArbRef(value), quotient);
    if (flint::arb_gt(value, high)) {
        return AnalyticQuotientDecision::relation_defect;
    }
    if (flint::arb_lt(value, low) ||
        flint::arb_contains_fmpq(flint::ArbConstRef(value), low_q) ||
        flint::arb_contains_fmpq(flint::ArbConstRef(value), high_q)) {
        return AnalyticQuotientDecision::precision_inconclusive;
    }
    return AnalyticQuotientDecision::finished;
}

#if defined(SILEX_ENABLE_LOGGING) && SILEX_ENABLE_LOGGING
static const char* bad_check_decision_name(AnalyticQuotientDecision decision)
        noexcept {
    switch (decision) {
        case AnalyticQuotientDecision::finished:
            return "finished";
        case AnalyticQuotientDecision::relation_defect:
            return "relation_defect";
        case AnalyticQuotientDecision::precision_inconclusive:
            return "precision_inconclusive";
    }
    return "unknown";
}
#endif

static void log_analytic_finish_check(
        const DiagnosticsContext* diagnostics,
        const ClassGroupContext& context,
        flint::ArbConstRef quotient,
        slong precision,
        AnalyticQuotientDecision decision) noexcept {
#if defined(SILEX_ENABLE_LOGGING) && SILEX_ENABLE_LOGGING
    if (!log_enabled(diagnostics, DiagnosticsModule::class_group,
                     LogLevel::detail)) {
        return;
    }
    char detail[256];
    std::snprintf(detail, sizeof(detail),
                  "relations=%ld rank=%ld quotient_mid=%.17g "
                  "precision=%ld decision=%s",
                  static_cast<long>(context.relation_count()),
                  static_cast<long>(context.relation_rank()),
                  arb_midpoint_double(quotient),
                  static_cast<long>(precision),
                  bad_check_decision_name(decision));
    log_emit(diagnostics, DiagnosticsModule::class_group, LogLevel::detail,
             __func__, "analytic finish check", detail);
#else
    (void)diagnostics;
    (void)context;
    (void)quotient;
    (void)precision;
    (void)decision;
#endif
}

static bool analytic_finish_product(flint::ArbRef out,
                                  RelationSearchControlState& route_state,
                                  const Order& order,
                                  slong precision,
                                  const DiagnosticsContext* diagnostics,
                                  detail::ZetaBfResidueDegreeCache*
                                          residue_degree_cache)
        noexcept {
    if (route_state.analytic_finish_product_valid &&
        route_state.analytic_finish_product_precision == precision) {
        flint::arb_set(out, flint::ArbConstRef(
                                    route_state.analytic_finish_product));
        return true;
    }

    {
        SILEX_PROFILE_SCOPE(
                diagnostics, DiagnosticsModule::class_group,
                "class_group.analytic_finish_inverse_residue_product");
        flint::Fmpz torsion_order;
        Element torsion_generator;
        if (detail::class_regulator_product_estimate_with_diagnostics(
                    flint::ArbRef(route_state.analytic_finish_product), order,
                    precision, diagnostics, residue_degree_cache,
                    &torsion_order, &torsion_generator)) {
            route_state.analytic_finish_product_valid = true;
            route_state.analytic_finish_product_precision = precision;
            flint::fmpz_set(
                    flint::FmpzRef(
                            route_state.analytic_finish_torsion_order),
                    flint::FmpzConstRef(torsion_order));
            route_state.analytic_finish_torsion_generator =
                    std::move(torsion_generator);
            route_state.analytic_finish_torsion_valid =
                    flint::fmpz_sgn(flint::FmpzConstRef(
                            route_state.analytic_finish_torsion_order)) > 0 &&
                    route_state.analytic_finish_torsion_generator
                            .is_defined();
            flint::arb_set(
                    out,
                    flint::ArbConstRef(route_state.analytic_finish_product));
            return true;
        }
    }

    SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::class_group,
                        "class_group.analytic_finish_zeta_product");
    if (!zeta_class_regulator_product(
                flint::ArbRef(route_state.analytic_finish_product), order,
                precision)) {
        route_state.analytic_finish_product_valid = false;
        route_state.analytic_finish_product_precision = 0;
        route_state.analytic_finish_torsion_generator.clear();
        route_state.analytic_finish_torsion_valid = false;
        return false;
    }
    route_state.analytic_finish_product_valid = true;
    route_state.analytic_finish_product_precision = precision;
    route_state.analytic_finish_torsion_generator.clear();
    route_state.analytic_finish_torsion_valid = false;
    flint::arb_set(out,
                   flint::ArbConstRef(route_state.analytic_finish_product));
    return true;
}

// Returns the finish check's embedding context refined to `precision`.
// A context kept from an earlier check is reused only while it holds roots
// computed at exactly this precision for this field; otherwise a new one is
// built and refined, as each check did before.
static EmbeddingContext* analytic_finish_embeddings(
        RelationSearchControlState& route_state,
        const NumberField& field,
        slong precision) noexcept {
    EmbeddingContext& embeddings = route_state.analytic_finish_embeddings;
    if (route_state.analytic_finish_embedding_precision == precision &&
        embeddings.is_defined() && embeddings.is_set() &&
        embeddings.precision() == precision &&
        embeddings.parent() != nullptr &&
        embeddings.parent()->has_same_data(field)) {
        return &embeddings;
    }

    route_state.analytic_finish_embedding_precision = 0;
    embeddings = EmbeddingContext(field);
    if (!embeddings.is_defined() || !embeddings.refine(precision)) {
        embeddings.clear();
        return nullptr;
    }
    route_state.analytic_finish_embedding_precision = precision;
    return &embeddings;
}

// Drops the kept embedding context and its log cache once the check has
// finished, so the cache does not outlive the relation search.
static AnalyticFinishDecision release_analytic_finish_embeddings(
        RelationSearchControlState& route_state) noexcept {
    route_state.analytic_finish_embeddings.clear();
    route_state.analytic_finish_embedding_precision = 0;
    return AnalyticFinishDecision::finished;
}

// The lazy-subset finish (relation-subset regulator product).
//
// The full finish check below takes a basis of the kernel of the whole
// relation matrix A (n relations, rank rk).  Its unit logs span the unit
// lattice L of the relations, with regulator R, and the check stops when
// q = h R / A_hR lies in the window (0.75, 1.3) of bad_check_quotient.
//
// The subset check takes rk relations independent modulo a prime p
// (independent mod p, so independent over Q; with rank A = rk the subset
// matrix A_S then has exact rank rk, the precondition of
// finish_relation_kernel_basis) and the first unit_rank +
// kLazyFinishSubsetExtraRows other stored relations.  Its kernel is
// ker(A) restricted to the subset coordinates, so its unit logs span a full
// rank sublattice L_S of L (the regulator product checks that rank), of
// regulator k R with k >= 1 an integer.  h comes from all relations, so the
// subset quotient is q_S = k q.
//
// Under the assumptions the full check needs to conclude index one (the hR
// estimate within a factor 0.65 of hR, and an integral index, i.e. a
// generating factor base), a subset quotient in the window forces k = 1 and
// q_S = q: the full check would stop too.  Outside them the two checks can
// stop at different relation counts.  No exact test of k = 1 exists here, so
// only a "finished" subset decision is taken; a subset defect or an
// inconclusive subset quotient falls back to the full check (k q > 1.3 says
// nothing about q).  The finish decides only when the relation search stops:
// the published class group, regulator and units are built from the full
// relations downstream and proven there.
//
// The subset is tried only in proven computations (the finish's requested
// certification), on a field of positive unit rank, and only on the first
// check of a relation search or after a full check that did not report a
// relation defect (RelationSearchControlState::
// analytic_finish_subset_allowed): after a defect the next check is, on the
// rows measured, a defect again, which the subset cannot decide.
constexpr slong kLazyFinishSubsetExtraRows = 12;
// 2^60 - 93, prime.
constexpr ulong kLazyFinishSubsetPrime = 1152921504606846883UL;

enum class LazyFinishSubsetOutcome {
    unavailable,
    finished,
    relation_defect,
    precision_inconclusive
};

// The relation-subset probe: unit logs of finish_relation_kernel_basis of
// the subset described above, with the regulator pivot selection.  False
// when the subset is not available (too few relations, a rank deficit mod p,
// a subset that is all relations, a subset whose exact rank is not the
// context's relation rank, or a pivot selection short of `rank`).
static bool lazy_finish_subset_probe(detail::HnfUnitPivotProbe& probe,
                                     const ClassGroupContext& context,
                                     EmbeddingContext& embeddings,
                                     const Order& order,
                                     slong precision,
                                     slong rank,
                                     slong extra_rows) noexcept {
    probe.clear();
    const NumberField* const field = order.parent();
    const slong relation_count = context.relation_count();
    const slong generator_count = context.generator_count();
    const slong relation_rank = context.relation_rank();
    slong places = 0;
    Signature sig;
    if (field == nullptr || rank <= 0 || extra_rows < 0 ||
        relation_rank <= 0 || generator_count <= 0 ||
        relation_count < relation_rank + rank + extra_rows + 1 ||
        !detail::compact_places(places, embeddings) || places != rank + 1 ||
        !signature(sig, *field)) {
        return false;
    }
    flint::FmpzMat relations(relation_count, generator_count);
    if (!context.relations(flint::FmpzMatRef(relations))) {
        return false;
    }

    // The first relations independent mod p: the pivot columns of the
    // reduced row echelon form of the transposed relation matrix.
    std::vector<char> in_subset(static_cast<std::size_t>(relation_count), 0);
    {
        flint::NmodMat transposed(generator_count, relation_count,
                                  kLazyFinishSubsetPrime);
        for (slong i = 0; i < relation_count; ++i) {
            for (slong j = 0; j < generator_count; ++j) {
                nmod_mat_entry(transposed.raw(), j, i) = fmpz_fdiv_ui(
                        fmpz_mat_entry(relations.raw(), i, j),
                        kLazyFinishSubsetPrime);
            }
        }
        const slong pivots = nmod_mat_rref(transposed.raw());
        if (pivots != relation_rank) {
            return false;
        }
        for (slong r = 0; r < pivots; ++r) {
            for (slong c = 0; c < relation_count; ++c) {
                if (nmod_mat_entry(transposed.raw(), r, c) != 0) {
                    in_subset[static_cast<std::size_t>(c)] = 1;
                    break;
                }
            }
        }
    }
    slong extras = rank + extra_rows;
    for (slong i = 0; i < relation_count && extras > 0; ++i) {
        if (in_subset[static_cast<std::size_t>(i)] == 0) {
            in_subset[static_cast<std::size_t>(i)] = 1;
            --extras;
        }
    }
    std::vector<slong> subset;
    for (slong i = 0; i < relation_count; ++i) {
        if (in_subset[static_cast<std::size_t>(i)] != 0) {
            subset.push_back(i);
        }
    }
    const slong subset_count = static_cast<slong>(subset.size());
    if (extras > 0 || subset_count != relation_rank + rank + extra_rows ||
        subset_count >= relation_count) {
        return false;
    }

    flint::FmpzMat subset_relations(subset_count, generator_count);
    for (slong a = 0; a < subset_count; ++a) {
        for (slong j = 0; j < generator_count; ++j) {
            fmpz_set(fmpz_mat_entry(subset_relations.raw(), a, j),
                     fmpz_mat_entry(relations.raw(), subset[a], j));
        }
    }
    // finish_relation_kernel_basis needs the exact rank of its input: the
    // pivots mod p give rank(A_S) >= relation_rank, and this check gives
    // equality.  relation_rank is taken to be the exact rank of A, which the
    // full path checks in hnf_unit_coefficients; L_S lies in L_full whatever
    // the rank, since every kernel row passes the exact check v A_S = 0.
    if (::fmpz_mat_rank(subset_relations.raw()) != relation_rank) {
        return false;
    }
    flint::FmpzMat kernel(0, 0);
    if (!detail::finish_relation_kernel_basis(
                kernel, nullptr, flint::FmpzMatConstRef(subset_relations),
                relation_rank)) {
        return false;
    }
    const slong unit_rows = flint::fmpz_mat_nrows(kernel);
    if (unit_rows != subset_count - relation_rank ||
        flint::fmpz_mat_ncols(kernel) != subset_count) {
        return false;
    }

    flint::ArbMat relation_logs(subset_count, places);
    flint::ArbVec row_logs(places);
    Element generator(*field);
    for (slong a = 0; a < subset_count; ++a) {
        if (!context.relation_generator(generator, subset[a]) ||
            !silex::logarithmic_embedding(flint::ArbVecRef(row_logs),
                                          embeddings, generator,
                                          LogEmbeddingMode::product,
                                          precision)) {
            return false;
        }
        for (slong place = 0; place < places; ++place) {
            flint::arb_set(
                    flint::arb_mat_entry_ref(relation_logs, a, place),
                    flint::ArbConstRef(row_logs.data() + place));
        }
    }
    flint::ArbMat unit_logs(unit_rows, places);
    for (slong d = 0; d < unit_rows; ++d) {
        for (slong a = 0; a < subset_count; ++a) {
            const auto exponent = flint::fmpz_mat_entry(
                    flint::FmpzMatConstRef(kernel), d, a);
            if (flint::fmpz_is_zero(exponent)) {
                continue;
            }
            for (slong place = 0; place < places; ++place) {
                flint::arb_addmul_fmpz(
                        flint::arb_mat_entry_ref(unit_logs, d, place),
                        flint::arb_mat_entry_ref(
                                flint::ArbMatConstRef(relation_logs), a,
                                place),
                        exponent, precision);
            }
        }
    }
    std::vector<slong> selected;
    if (regulator_pivot_unit_indices(selected, unit_logs, sig, rank, places,
                                     precision) !=
                RegulatorPivotOutcome::success ||
        static_cast<slong>(selected.size()) != rank) {
        return false;
    }
    probe.unit_logs = std::move(unit_logs);
    probe.selected = std::move(selected);
    probe.precision = precision;
    probe.relation_count = relation_count;
    probe.relation_rank = relation_rank;
    probe.valid = true;
    probe.lazy_subset = true;
    return true;
}

// The subset quotient q_S = h R_S / A_hR and its bad_check_quotient
// decision; unavailable when the subset probe or its regulator product is.
static LazyFinishSubsetOutcome lazy_finish_subset_check(
        flint::Arb& quotient,
        ClassGroupContext& context,
        RelationSearchControlState& route_state,
        const Order& order,
        EmbeddingContext& embeddings,
        slong precision,
        slong rank,
        slong extra_rows,
        const DiagnosticsContext* diagnostics) noexcept {
    SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::class_group,
                        "class_group.analytic_finish_subset_check");
    detail::HnfUnitPivotProbe probe;
    if (!lazy_finish_subset_probe(probe, context, embeddings, order,
                                  precision, rank, extra_rows)) {
        return LazyFinishSubsetOutcome::unavailable;
    }
    flint::Arb analytic_hR;
    if (!analytic_finish_product(
                flint::ArbRef(analytic_hR), route_state, order, precision,
                diagnostics,
                detail::ClassUnitTransactionAccess::
                        relation_factor_base_plan_residue_degrees(context,
                                                                  order))) {
        return LazyFinishSubsetOutcome::unavailable;
    }
    flint::Arb candidate_hR;
    slong independent_units = 0;
    if (detail::hnf_class_regulator_product(
                flint::ArbRef(candidate_hR), independent_units, order,
                context, embeddings, flint::ArbConstRef(analytic_hR),
                nullptr, precision, &probe) !=
                RegulatorPivotOutcome::success ||
        independent_units != rank) {
        return LazyFinishSubsetOutcome::unavailable;
    }
    flint::arb_div(quotient, candidate_hR, analytic_hR, precision);
    switch (bad_check_quotient(flint::ArbConstRef(quotient), precision)) {
        case AnalyticQuotientDecision::finished:
            return LazyFinishSubsetOutcome::finished;
        case AnalyticQuotientDecision::relation_defect:
            return LazyFinishSubsetOutcome::relation_defect;
        case AnalyticQuotientDecision::precision_inconclusive:
            return LazyFinishSubsetOutcome::precision_inconclusive;
    }
    return LazyFinishSubsetOutcome::unavailable;
}

struct LazyFinishSubsetSetting {
    bool enabled = false;
    slong extra_rows = kLazyFinishSubsetExtraRows;
};

static AnalyticFinishDecision run_analytic_finish_check(
        ClassGroupContext& context,
        RelationSearchControlState& route_state,
        bool& goal_reached,
        const Order& order,
        const ClassGroupRelationOptions& options,
        bool allow_rank_zero_regulator_reconstruction,
        bool factor_base_restart_available,
        HnfFinishWorkspace* finish_workspace,
        const DiagnosticsContext* diagnostics,
        LazyFinishSubsetSetting lazy_subset) noexcept {
    SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::class_group,
                        "class_group.apply_analytic_finish_check");
    if (!goal_reached) {
        return AnalyticFinishDecision::incomplete;
    }
    if (route_state.candidates_tried >= options.max_candidates ||
        route_state.accepted_relations >= options.max_relations ||
        !context.has_presentation() || order.parent() == nullptr) {
        return release_analytic_finish_embeddings(route_state);
    }

    for (;;) {
        const slong precision = route_state.analytic_finish_precision;
        flint::Arb analytic_hR;
        flint::Arb candidate_hR;
        flint::Arb quotient;

        EmbeddingContext* const embeddings_ptr = analytic_finish_embeddings(
                route_state, *order.parent(), precision);
        if (embeddings_ptr == nullptr) {
            SILEX_LOG(diagnostics, DiagnosticsModule::class_group,
                      LogLevel::detail,
                      "analytic finish embedding setup failed");
            return AnalyticFinishDecision::failed;
        }
        EmbeddingContext& embeddings = *embeddings_ptr;

        slong unit_target_rank = -1;
        slong independent_units = -1;
        if (!unit_rank(unit_target_rank, *order.parent())) {
            SILEX_LOG(diagnostics, DiagnosticsModule::class_group,
                      LogLevel::detail,
                      "analytic finish unit-rank setup failed");
            return AnalyticFinishDecision::failed;
        }
        if (lazy_subset.enabled && unit_target_rank > 0 &&
            route_state.analytic_finish_subset_allowed) {
            flint::Arb subset_quotient;
            const LazyFinishSubsetOutcome subset_outcome =
                    lazy_finish_subset_check(
                            subset_quotient, context,
                            route_state, order, embeddings, precision,
                            unit_target_rank, lazy_subset.extra_rows,
                            diagnostics);
            AnalyticFinishSubsetSeams::record(
                    subset_outcome == LazyFinishSubsetOutcome::finished);
            if (subset_outcome == LazyFinishSubsetOutcome::finished) {
                SILEX_PROFILE_EVENT(
                        diagnostics, DiagnosticsModule::class_group,
                        "class_group.analytic_finish_subset_finished");
                log_analytic_finish_check(
                        diagnostics, context,
                        flint::ArbConstRef(subset_quotient), precision,
                        AnalyticQuotientDecision::finished);
                return release_analytic_finish_embeddings(route_state);
            }
            SILEX_PROFILE_EVENT(diagnostics, DiagnosticsModule::class_group,
                                "class_group.analytic_finish_subset_fallback");
        }
        // The probe keeps the pre-probe's unit-log matrix and pivot
        // selection for the regulator product below, which would otherwise
        // rebuild both from the same relations at the same precision.
        detail::HnfUnitPivotProbe unit_probe;
        const RegulatorPivotOutcome preprobe_outcome =
                detail::hnf_independent_unit_count(
                        independent_units, order, context, embeddings,
                        finish_workspace, precision, &unit_probe);
        const RegulatorPivotFinishAction preprobe_action =
                route_regulator_pivot_outcome(
                        route_state, goal_reached,
                        RegulatorPivotFinishPath::independent_unit_preprobe,
                        preprobe_outcome, independent_units, unit_target_rank,
                        factor_base_restart_available, diagnostics);
        if (preprobe_action ==
            RegulatorPivotFinishAction::retry_precision) {
            continue;
        }
        if (preprobe_action ==
            RegulatorPivotFinishAction::restart_factor_base) {
            return AnalyticFinishDecision::restart_factor_base;
        }
        if (preprobe_action ==
            RegulatorPivotFinishAction::request_relations) {
            return AnalyticFinishDecision::analytic_needs_more_relations;
        }
        if (preprobe_action == RegulatorPivotFinishAction::failed) {
            SILEX_LOG(diagnostics, DiagnosticsModule::class_group,
                      LogLevel::detail,
                      "analytic finish HNF unit-column probe failed");
            return AnalyticFinishDecision::failed;
        }

        if (!analytic_finish_product(flint::ArbRef(analytic_hR),
                                          route_state, order, precision,
                                          diagnostics,
                                          detail::ClassUnitTransactionAccess::
                                                  relation_factor_base_plan_residue_degrees(
                                                          context,
                                                          order))) {
            SILEX_LOG(diagnostics, DiagnosticsModule::class_group,
                      LogLevel::detail,
                      "analytic finish zeta product failed");
            return AnalyticFinishDecision::failed;
        }

        slong product_independent_units = 0;
        const RegulatorPivotOutcome product_outcome =
                (unit_target_rank > 0 || allow_rank_zero_regulator_reconstruction)
                        ? detail::hnf_class_regulator_product(
                                  flint::ArbRef(candidate_hR),
                                  product_independent_units, order, context,
                                  embeddings, flint::ArbConstRef(analytic_hR),
                                  finish_workspace, precision, &unit_probe)
                        : RegulatorPivotOutcome::precision_inconclusive;
        const RegulatorPivotFinishAction product_action =
                route_regulator_pivot_outcome(
                        route_state, goal_reached,
                        RegulatorPivotFinishPath::regulator_product,
                        product_outcome, product_independent_units,
                        unit_target_rank, factor_base_restart_available,
                        diagnostics);
        if (product_action ==
            RegulatorPivotFinishAction::retry_precision) {
            continue;
        }
        if (product_action ==
            RegulatorPivotFinishAction::restart_factor_base) {
            return AnalyticFinishDecision::restart_factor_base;
        }
        if (product_action ==
            RegulatorPivotFinishAction::request_relations) {
            return AnalyticFinishDecision::analytic_needs_more_relations;
        }
        if (product_action == RegulatorPivotFinishAction::failed) {
            SILEX_LOG(diagnostics, DiagnosticsModule::class_group,
                      LogLevel::detail,
                      "reconstruct_regulator pivot/product failed");
            return AnalyticFinishDecision::failed;
        }

        flint::arb_div(quotient, candidate_hR, analytic_hR, precision);
        const AnalyticQuotientDecision check = bad_check_quotient(
                flint::ArbConstRef(quotient), precision);
        log_analytic_finish_check(diagnostics, context,
                                       flint::ArbConstRef(quotient),
                                       precision, check);
        route_state.analytic_finish_subset_allowed =
                check != AnalyticQuotientDecision::relation_defect;
        if (check == AnalyticQuotientDecision::finished) {
            return release_analytic_finish_embeddings(route_state);
        }
        if (check == AnalyticQuotientDecision::relation_defect) {
            break;
        }
        if (factor_base_restart_available &&
            precision_restart_due(route_state)) {
            return request_factor_base_restart(route_state,
                                                    diagnostics);
        }
        if (!increase_analytic_finish_precision(route_state,
                                                     diagnostics)) {
            return AnalyticFinishDecision::failed;
        }
    }

    return request_analytic_extra_relations(
            route_state, goal_reached, 1, true, diagnostics,
            "reconstruct_regulator-style check requested one more relation");
}

AnalyticFinishDecision apply_analytic_finish_check(
        ClassGroupContext& context,
        RelationSearchControlState& route_state,
        bool& goal_reached,
        const Order& order,
        const ClassGroupRelationOptions& options,
        bool allow_rank_zero_regulator_reconstruction,
        bool factor_base_restart_available,
        HnfFinishWorkspace* finish_workspace,
        const DiagnosticsContext* diagnostics) noexcept {
    LazyFinishSubsetSetting lazy_subset;
    lazy_subset.enabled =
            (options.requested_certification == CertificationMode::proven ||
             detail::ClassUnitTransactionAccess::proven_run(context)) &&
            !AnalyticFinishSubsetSeams::disabled();
    return run_analytic_finish_check(
            context, route_state, goal_reached, order, options,
            allow_rank_zero_regulator_reconstruction,
            factor_base_restart_available, finish_workspace, diagnostics,
            lazy_subset);
}

}  // namespace silex::detail::relation_search

namespace silex::detail {

EmbeddingContext* AnalyticFinishTestEntry::embeddings(
        relation_search::RelationSearchControlState& route_state,
        const NumberField& field,
        slong precision) noexcept {
    return relation_search::analytic_finish_embeddings(route_state, field, precision);
}

int AnalyticFinishTestEntry::subset_check(
        flint::Arb& quotient,
        ClassGroupContext& context,
        relation_search::RelationSearchControlState& route_state,
        const Order& order,
        slong precision,
        slong extra_rows) noexcept {
    slong rank = -1;
    EmbeddingContext* const embeddings =
            order.parent() == nullptr
            ? nullptr
            : relation_search::analytic_finish_embeddings(
                      route_state, *order.parent(), precision);
    if (embeddings == nullptr || !unit_rank(rank, *order.parent())) {
        return 0;
    }
    switch (relation_search::lazy_finish_subset_check(
            quotient, context, route_state, order, *embeddings, precision,
            rank, extra_rows, nullptr)) {
        case relation_search::LazyFinishSubsetOutcome::unavailable:
            return 0;
        case relation_search::LazyFinishSubsetOutcome::finished:
            return 1;
        case relation_search::LazyFinishSubsetOutcome::relation_defect:
            return 2;
        case relation_search::LazyFinishSubsetOutcome::precision_inconclusive:
            return 3;
    }
    return 0;
}

relation_search::AnalyticFinishDecision
AnalyticFinishTestEntry::check_with_subset(
        ClassGroupContext& context,
        relation_search::RelationSearchControlState& route_state,
        bool& goal_reached,
        const Order& order,
        const ClassGroupRelationOptions& options,
        HnfFinishWorkspace* finish_workspace,
        slong extra_rows) noexcept {
    relation_search::LazyFinishSubsetSetting lazy_subset;
    lazy_subset.enabled = true;
    lazy_subset.extra_rows = extra_rows;
    return relation_search::run_analytic_finish_check(
            context, route_state, goal_reached, order, options, false, false,
            finish_workspace, nullptr, lazy_subset);
}

}  // namespace silex::detail
