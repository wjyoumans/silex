#pragma once

#include <silex/class_group.hpp>
#include <silex/diagnostics.hpp>
#include <silex/flint/arb.hpp>
#include <silex/flint/arb_mat.hpp>
#include <silex/flint/arb_vec.hpp>
#include <silex/order_unit.hpp>

#include <atomic>
#include <vector>

#include "relation_unit_internal.hpp"
#include "../zeta/zeta_internal.hpp"

namespace silex {

namespace detail {

inline constexpr slong kDefaultComputePrecision = 160;
inline constexpr slong kComputeSatAuxTarget = 1;
inline constexpr slong kComputeSatAuxStart = 2;
inline constexpr slong kComputeSatAuxMax = 31;
// Upper end of the bounded auxiliary-prime pre-scan in prove_index_bound.  It
// is not a proof limit: an ell < kComputeProofAuxMax whose pre-scan leaves a
// nonempty character kernel continues with the unbounded reference `saturate!`
// scan, and every ell >= kComputeProofAuxMax uses that scan directly.
inline constexpr slong kComputeProofAuxMax = 1000;
// Upper end of the auxiliary primes q of the ell-local class-relation
// saturation proof in the proven paired transaction
// (prove_relation_saturation_dlog_ell_).  It is neither a proof limit nor a
// fixed resource bound.  The source bnfcertify local check (2.17.3
// src/basemath/buch3.c:primecertify, lines 1086-1146) walks every prime
// q = 1 mod p from u_forprime_arith_init(&T, 1, ULONG_MAX, 1, p) until the
// character matrix reaches full rank; the proof does the same over the whole
// machine-word range of q, and checks every q it uses exactly as before.
// The pair it proves passed the Belabas-Friedman index-one test, so under
// GRH its relations are saturated and the scan ends at full rank, as
// primecertify does on a bnfinit result.  Silex has no in-library time
// limit: only the caller's time or memory limit on the request (for example
// a process timeout) stops a longer scan, and a stopped request publishes
// nothing, so no result is labelled proven.  A scan that reaches the end of
// the range records the ell-local proof as unavailable and the request
// fails closed.
inline constexpr ulong kComputeProofClassAuxMax = UWORD_MAX;
inline constexpr slong kComputeProofRetryAuxMax = 127;
inline constexpr slong kComputeSatMaxPasses = 2;
inline constexpr slong kComputeRevalidateMaxPasses = 1;
inline constexpr slong kRankOneAdaptiveSurplus = 5;
inline constexpr slong kUnitCandidateBatchTarget = 10;
inline constexpr slong kComputeAnalyticBumpMaxPasses = 4;
inline constexpr slong kComputeAnalyticBumpStepMax = 4;
inline constexpr slong kComputePostFinitePhaseBudget = 64;

inline slong max_slong(slong left, slong right) noexcept {
    return left > right ? left : right;
}

inline slong min_slong(slong left, slong right) noexcept {
    return left < right ? left : right;
}

// Relations per refill of the grh class/unit loop
// (compute_with_relation_class_group_): the reference
// `class_group_new_relations_via_lll` slice returns after 2 once h > 0
// (reference source Clgp/Main_LLL.jl).
inline constexpr slong kRelationRefillInitial = 2;

// Consecutive repeated validations a grh refill waits for before it grows
// (see next_relation_refill_target).
inline constexpr slong kRelationRefillGrowthRepeats = 2;

// The refill target of the next grh class/unit loop slice.
// `repeated_rounds` counts the consecutive validations, up to the one just
// run, that each ended with the same index bound (> 1) as the one before
// the previous refill while that refill left the class order unchanged:
// refills that gave no measurable progress.  Once that count reaches
// kRelationRefillGrowthRepeats the target doubles (a Silex rule, not in
// the reference: a long stall of 2-relation rounds becomes a few larger
// refills, each followed by one validation).  A single repeat keeps the
// reference 2: on the release corpus the next 2-relation slice usually ends
// a one-round stall, and growing there only added relations.  Any round
// without a repeat restarts at 2.  Saturates at WORD_MAX; the
// route's max_relations cap still bounds every slice.
inline slong next_relation_refill_target(slong current,
                                         slong repeated_rounds) noexcept {
    if (repeated_rounds < kRelationRefillGrowthRepeats ||
        current < kRelationRefillInitial) {
        return kRelationRefillInitial;
    }
    return current > WORD_MAX / 2 ? WORD_MAX : 2 * current;
}

// grh refill rounds that end without a full-rank unit candidate, including
// rounds that skip unit extraction (unit rank > 0), after which the refill target also grows
// (stalled_unit_relation_refill_target), and the target that growth stops
// at.
inline constexpr slong kRelationRefillRankStallStart = 4;
inline constexpr slong kRelationRefillRankStallCap = 8;

// The refill target of the next grh class/unit loop slice once
// `rank_stalls` refill rounds, counting the one just run, ended without a
// full-rank unit candidate: `current` (next_relation_refill_target)
// before the kRelationRefillRankStallStart-th such round, and from then on
// at least twice `previous`, the target of the previous slice (at least
// kRelationRefillInitial), up to kRelationRefillRankStallCap; a larger
// `current` stays.  A Silex rule, not in the reference: on the grh release
// corpus most rows reach full unit rank within three such rounds and keep
// the reference 2-relation slices, while the few that stall longer
// (degree 4 to 6) reach it in fewer, larger slices.  Starting earlier, or
// stopping below 8, made rows that are a few slices from full rank run
// into the first attempt's relation budget and redo the computation.
inline slong stalled_unit_relation_refill_target(slong current,
                                                 slong previous,
                                                 slong rank_stalls) noexcept {
    if (rank_stalls < kRelationRefillRankStallStart) {
        return current;
    }
    const slong grown = previous >= kRelationRefillRankStallCap / 2
            ? kRelationRefillRankStallCap
            : 2 * max_slong(previous, kRelationRefillInitial);
    return max_slong(current, grown);
}

// Failed analytic finish checks of the proven class/unit relation prepass
// (run_relation_production_prepass_route_, class_group/relation_production.cpp)
// from which a random-relation refinement asks for a growing batch
// (next_finish_refinement_batch), and the batch that growth stops at.  The
// same start as kRelationRefillRankStallStart; the cap is twice
// kRelationRefillRankStallCap.  Of the caps 8, 12, 16, 24 and 32, 16 took
// the fewest instructions on simplest quartic t = 10, the only proven
// benchmark row whose batches pass 8, and fewer than 8 on simplest quartics
// t = 11, 24 and 46, the other fields of that family with t <= 60 whose
// batches do.
inline constexpr slong kFinishRefinementStallStart = 4;
inline constexpr slong kFinishRefinementStallCap = 16;

// The relation batch of the next random-relation refinement once at least
// kFinishRefinementStallStart analytic finish checks have failed:
// twice `previous`, the batch of the previous such refinement (1 before
// the first), up to kFinishRefinementStallCap; so 2, 4, 8, 16, 16, ...  A
// Silex rule, not in the reference, whose relation loop asks for one
// relation after each failed regulator check (see the class/unit
// relation-loop notes in docs/reference/algorithms_and_sources.rst); the
// prepass mirrors that until the start.  On the proven release corpus a
// row that fails more checks (simplest quartic t = 10, about 70) then
// reaches the finish in fewer, larger refinements.  The refinement's
// target is stalled_finish_refinement_target.
inline slong next_finish_refinement_batch(slong previous) noexcept {
    return previous >= kFinishRefinementStallCap / 2
            ? kFinishRefinementStallCap
            : 2 * max_slong(previous, 1);
}

// The relation target of a random-relation refinement that asks for
// `batch` more relations: `relation_count` plus `batch`, at most
// `max_relations` in all, or `target` when that is larger.
inline slong stalled_finish_refinement_target(slong target,
                                              slong relation_count,
                                              slong max_relations,
                                              slong batch) noexcept {
    const slong room = max_relations - relation_count;
    const slong grown = relation_count + (batch < room ? batch : room);
    return max_slong(target, grown);
}

bool rank_zero_torsion(flint::FmpzRef best_order,
                       OrderElement& best_generator,
                       const Order& order) noexcept;

enum class ValidateRefineOutcome {
    not_run,
    proven,
    not_proven_request,
    analytic_unavailable,
    analytic_inconclusive,
    index_one_publication_failed,
    class_saturation_failed,
    no_progress,
    unit_refinement_failed,
    local_rank_unavailable,
    pass_cap_reached
};

struct ValidateRefineSummary {
    ValidateRefineOutcome outcome = ValidateRefineOutcome::not_run;
    flint::Fmpz last_index_bound;
    bool class_progress = false;
    bool unit_progress = false;

    void reset() noexcept {
        outcome = ValidateRefineOutcome::not_run;
        flint::fmpz_zero(flint::FmpzRef(last_index_bound));
        class_progress = false;
        unit_progress = false;
    }
};

class TestHookAccess;

// Switches that only detail::TestHookAccess (test/test_hook_access.hpp) can
// set; compute.cpp reads them on cold failure paths.  All are off by default
// and no production code sets them, so a normal run never sees them.  Relaxed
// atomics so a reader never races with a test setting them.
class ComputeTestSeams {
public:
    // compute_with_class_group: after a failed candidate attempt, forget the
    // validation summary, as if validation never ran.
    static bool forget_validation_summary() noexcept {
        return forget_validation_summary_.load(std::memory_order_relaxed);
    }
    // compute_with_relation_class_group_: true once per arming, when the
    // continuation should skip its extend_tentative_relations_ call and act
    // as if it returned true without appending a relation.  Reading consumes
    // the arming, so a later continuation runs normally.
    static bool take_continuation_appends_nothing() noexcept {
        return continuation_appends_nothing_.exchange(
                false, std::memory_order_relaxed);
    }
    // grh_factor_base_bound (class_unit_transaction.cpp): true while the
    // grh small-field first attempt (GrhSmallFieldBase) should not be
    // selected, so a grh transaction runs on the minimum-size base alone, as
    // it does on fields with no smaller base.  Read once per call.
    static bool grh_small_field_disabled() noexcept {
        return grh_small_field_disabled_.load(std::memory_order_relaxed);
    }
    // select_policy (class_unit_transaction.cpp): true while a grh request
    // on a maximal real quadratic order should keep the LLL relation route
    // instead of the real quadratic form route, so a test written against
    // the LLL route's relations keeps reaching them.  Read once per call.
    static bool real_quadratic_form_route_disabled() noexcept {
        return real_quadratic_form_route_disabled_.load(
                std::memory_order_relaxed);
    }
    // select_small_field_base (class_unit_transaction.cpp): true while the
    // grh small-field bound should be floored at the proven generation
    // requirement at every degree, as above kGrhSmallFieldUnflooredMaxDegree,
    // so a test written against a floored base of degree 2 to 8 keeps
    // reaching it.  Read once per call.
    static bool grh_small_field_floor_forced() noexcept {
        return grh_small_field_floor_forced_.load(std::memory_order_relaxed);
    }
    // word_quotient_log_resolve (relation_kernel.cpp): counts the calls that
    // took each discrete-log route, so a test can observe the route choice
    // (shared walk below kWordQuotientLogBabyGiantBits bits of ell, baby-step
    // giant-step from there on).  One relaxed increment per call, which is
    // once per residue_quotient_log_column; it never changes a result.
    static void count_word_quotient_log_walk() noexcept {
        word_quotient_log_walk_calls_.fetch_add(
                1, std::memory_order_relaxed);
    }
    static void count_word_quotient_log_baby_giant() noexcept {
        word_quotient_log_baby_giant_calls_.fetch_add(
                1, std::memory_order_relaxed);
    }
    // word_quotient_log_baby_giant: true while its baby-step table
    // allocation should be treated as failed, so the call returns false and
    // word_quotient_log_resolve takes the shared walk.  Read once per call.
    static bool fail_word_quotient_log_table() noexcept {
        return fail_word_quotient_log_table_.load(std::memory_order_relaxed);
    }
    // reduce_relation_units_modulo (compute.cpp): true while every pass
    // whose reduction coordinates succeed should instead apply the fixed
    // approximate coefficients 1 on the first free generator of the first
    // value and 0 elsewhere, so the values change on every pass and the
    // coefficients never settle.  Read once per pass.
    static bool reduce_mod_units_fixed_approximate_coefficients() noexcept {
        return reduce_mod_units_fixed_approximate_coefficients_.load(
                std::memory_order_relaxed);
    }
    // reduce_relation_units_modulo: counts the passes that reached
    // kReduceModUnitsApproximateRetries approximate reductions at one
    // precision and fell through to the precision doubling.  One relaxed
    // increment on that cold path; it never changes a result.
    static void count_reduce_mod_units_retry_bound() noexcept {
        reduce_mod_units_retry_bound_hits_.fetch_add(
                1, std::memory_order_relaxed);
    }
    // compute_class_unit_transaction: counts the grh small-field
    // Galois-image retries it runs.  One relaxed increment per retry; it
    // never changes a result.
    static void count_grh_small_field_galois_image_retry() noexcept {
        grh_small_field_galois_image_retries_.fetch_add(
                1, std::memory_order_relaxed);
    }
    // compute_class_unit_transaction: counts the grh small-field
    // Galois-image retries it runs directly, without the first attempt.
    // One relaxed increment per such retry; it never changes a result.
    static void count_grh_small_field_direct_galois_image_retry() noexcept {
        grh_small_field_direct_galois_image_retries_.fetch_add(
                1, std::memory_order_relaxed);
    }
    // compute_class_unit_transaction: true while a field that could take
    // the grh small-field Galois-image retry directly runs the first
    // attempt instead, as before the direct retry.  Read once per
    // transaction.
    static bool grh_small_field_direct_retry_disabled() noexcept {
        return grh_small_field_direct_retry_disabled_.load(
                std::memory_order_relaxed);
    }

    // compute_class_unit_transaction: true while the grh small-field first
    // attempt, once selected, should not run and count as failed, so the
    // transaction takes its fallback to the minimum-size base.  Read once
    // per transaction.
    static bool grh_small_field_attempt_skipped() noexcept {
        return grh_small_field_attempt_skipped_.load(
                std::memory_order_relaxed);
    }
    // compute_class_unit_transaction: counts the minimum-size bases built
    // for a fallback from the grh small-field attempt, which
    // grh_factor_base_bound leaves unbuilt while that attempt is selected.
    // One relaxed increment per build; it never changes a result.
    static void count_grh_minimum_base_deferred_build() noexcept {
        grh_minimum_base_deferred_builds_.fetch_add(
                1, std::memory_order_relaxed);
    }

    // grh_small_field_early_rank_stall (class_unit_transaction.cpp): counts
    // the grh small-field first attempts it stops as rank-stalled.  One
    // relaxed increment per stop; it never changes a result.
    static void count_grh_small_field_early_rank_stall() noexcept {
        grh_small_field_early_rank_stalls_.fetch_add(
                1, std::memory_order_relaxed);
    }
    // run_class_unit_attempt (class_unit_transaction.cpp): records, once
    // per grh small-field first attempt that can stop early, its unit
    // extractions below full rank (grh_small_field_early_rank_stall's
    // count, which stops at kGrhSmallFieldEarlyStallExtractions).  One
    // relaxed store per attempt; it never changes a result.
    static void record_grh_small_field_unready_extractions(
            slong extractions) noexcept {
        grh_small_field_last_unready_extractions_.store(
                extractions, std::memory_order_relaxed);
    }

    // run_class_unit_attempt (class_unit_transaction.cpp): when nonnegative,
    // the grh small-field attempt's limit on relations left out of its
    // relation budget, in place of
    // grh_small_field_rank_neutral_relation_limit; negative, the default, no
    // override.  Read once per attempt.
    static slong grh_small_field_rank_neutral_relation_limit_override()
            noexcept {
        return grh_small_field_rank_neutral_relation_limit_override_.load(
                std::memory_order_relaxed);
    }

    // compute_with_relation_class_group_: true while a grh refill round
    // that left the unit group below full rank should not grow the next
    // refill (stalled_unit_relation_refill_target), so a test keeps reaching
    // the longer rank stalls of the 2-relation refills.  Read once per such
    // round.
    static bool rank_stall_refill_growth_disabled() noexcept {
        return rank_stall_refill_growth_disabled_.load(
                std::memory_order_relaxed);
    }

    // compute_with_relation_class_group_: true while the grh unit-rank
    // precheck (relation_unit_rank_short) should not run, so every round
    // runs its unit extraction.  Read once per round.
    static bool unit_rank_precheck_disabled() noexcept {
        return unit_rank_precheck_disabled_.load(std::memory_order_relaxed);
    }
    // compute_with_relation_class_group_: while positive, the next grh
    // round that would run the unit-rank precheck reports a rank deficit
    // without computing it, and the count drops by one.  Read once per such
    // round.
    static bool take_forced_unit_rank_precheck_short() noexcept {
        slong remaining = forced_unit_rank_precheck_short_.load(
                std::memory_order_relaxed);
        while (remaining > 0) {
            if (forced_unit_rank_precheck_short_.compare_exchange_weak(
                        remaining, remaining - 1,
                        std::memory_order_relaxed)) {
                return true;
            }
        }
        return false;
    }
    // run_relation_production_prepass_route_: counts the random sweeps a
    // grown finish refinement (next_finish_refinement_batch) repeats to reach
    // its batch.  Relaxed increments; never change a result.
    static void count_finish_refinement_repeat_sweep() noexcept {
        finish_refinement_repeat_sweeps_.fetch_add(1,
                                                   std::memory_order_relaxed);
    }
    // compute_with_relation_class_group_: counts the unit extractions the
    // precheck skipped and the skipped extractions run late at a
    // relation-search stall exit.  Relaxed increments; never change a
    // result.
    static void count_unit_rank_precheck_skip() noexcept {
        unit_rank_precheck_skips_.fetch_add(1, std::memory_order_relaxed);
    }
    static void count_unit_rank_precheck_late_extraction() noexcept {
        unit_rank_precheck_late_extractions_.fetch_add(
                1, std::memory_order_relaxed);
    }

    // run_relation_production_prepass_route_: true while a random-relation
    // refinement after kFinishRefinementStallStart failed analytic finish
    // checks should keep the scheduler's target instead of growing it
    // (next_finish_refinement_batch), so a test keeps reaching the longer
    // finish stalls of the reference refinement.  Read once per refinement
    // round.
    static bool finish_refinement_growth_disabled() noexcept {
        return finish_refinement_growth_disabled_.load(
                std::memory_order_relaxed);
    }

    // run_relation_production_prepass_route_: true while the proven
    // prepass of a degree-4 Galois order should keep the plain search after
    // kProvenGaloisImageStallStart failed analytic finish checks instead of
    // switching to the Galois-orbit search, so a test keeps reaching the
    // longer finish stalls of the plain prepass.  Read once per refinement
    // round.
    static bool proven_galois_crossover_disabled() noexcept {
        return proven_galois_crossover_disabled_.load(
                std::memory_order_relaxed);
    }

    // run_relation_production_prepass_route_: while positive, the next
    // random-relation refinement that grows its batch
    // (next_finish_refinement_batch) does not run its random pass, as if it
    // found no relation, and the count drops by one.  Read once per growing
    // refinement.
    static bool take_finish_refinement_empty_pass() noexcept {
        slong remaining =
                finish_refinement_empty_passes_.load(std::memory_order_relaxed);
        while (remaining > 0) {
            if (finish_refinement_empty_passes_.compare_exchange_weak(
                        remaining, remaining - 1, std::memory_order_relaxed)) {
                return true;
            }
        }
        return false;
    }

private:
    friend class TestHookAccess;
    inline static std::atomic<slong>
            grh_small_field_rank_neutral_relation_limit_override_{-1};
    inline static std::atomic<unsigned long> word_quotient_log_walk_calls_{0};
    inline static std::atomic<unsigned long>
            word_quotient_log_baby_giant_calls_{0};
    inline static std::atomic<bool> forget_validation_summary_{false};
    inline static std::atomic<bool> continuation_appends_nothing_{false};
    inline static std::atomic<bool> grh_small_field_disabled_{false};
    inline static std::atomic<bool> real_quadratic_form_route_disabled_{
            false};
    inline static std::atomic<bool> grh_small_field_floor_forced_{false};
    inline static std::atomic<bool> fail_word_quotient_log_table_{false};
    inline static std::atomic<bool>
            reduce_mod_units_fixed_approximate_coefficients_{false};
    inline static std::atomic<unsigned long>
            reduce_mod_units_retry_bound_hits_{0};
    inline static std::atomic<unsigned long>
            grh_small_field_galois_image_retries_{0};
    inline static std::atomic<unsigned long>
            grh_small_field_direct_galois_image_retries_{0};
    inline static std::atomic<bool> grh_small_field_direct_retry_disabled_{
            false};
    inline static std::atomic<unsigned long>
            grh_small_field_early_rank_stalls_{0};
    inline static std::atomic<slong>
            grh_small_field_last_unready_extractions_{-1};
    inline static std::atomic<bool> grh_small_field_attempt_skipped_{false};
    inline static std::atomic<bool> rank_stall_refill_growth_disabled_{false};
    inline static std::atomic<bool> unit_rank_precheck_disabled_{false};
    inline static std::atomic<slong> forced_unit_rank_precheck_short_{0};
    inline static std::atomic<unsigned long> unit_rank_precheck_skips_{0};
    inline static std::atomic<unsigned long>
            unit_rank_precheck_late_extractions_{0};
    inline static std::atomic<bool> finish_refinement_growth_disabled_{false};
    inline static std::atomic<bool> proven_galois_crossover_disabled_{false};
    inline static std::atomic<slong> finish_refinement_empty_passes_{0};
    inline static std::atomic<unsigned long>
            finish_refinement_repeat_sweeps_{0};
    inline static std::atomic<unsigned long>
            grh_minimum_base_deferred_builds_{0};
};

const char* validate_refine_outcome_name(ValidateRefineOutcome outcome)
        noexcept;
const char* validate_refine_outcome_profile_label(
        ValidateRefineOutcome outcome) noexcept;

// `unconditional` reports whether the product came from an unconditional
// route, and `bf_audit` receives the Belabas-Friedman audit data when it did
// not; `accept_grh_residue` takes the Belabas-Friedman residue for a grh
// request (see zeta_class_regulator_product_with_diagnostics).
bool analytic_class_regulator_product_for_validation(
        flint::ArbRef out,
        const Order& order,
        slong precision,
        const DiagnosticsContext* diagnostics,
        const FactorBase* residue_degree_base,
        ZetaBfResidueDegreeCache* residue_degree_cache = nullptr,
        bool* unconditional = nullptr,
        ZetaBfRouteAudit* bf_audit = nullptr,
        bool accept_grh_residue = false) noexcept;

// The grh index-one hR (zeta_class_regulator_product_index_one_with_
// diagnostics): a Belabas-Friedman value with log radius below
// 1/`log_radius_denominator` (1/4 for the coarse index-one test).
bool index_one_class_regulator_product_for_validation(
        flint::ArbRef out,
        ZetaBfRouteAudit& audit,
        const Order& order,
        slong precision,
        const DiagnosticsContext* diagnostics,
        const FactorBase* residue_degree_base,
        ZetaBfResidueDegreeCache* residue_degree_cache,
        ulong log_radius_denominator =
                kZetaBfIndexOneLogRadiusDenominator) noexcept;

bool bf_class_regulator_product_for_validation(
        flint::ArbRef out,
        flint::ArbRef error_bound,
        ulong& cutoff,
        slong& work_precision,
        const Order& order,
        ulong max_cutoff,
        slong precision,
        const DiagnosticsContext* diagnostics,
        const FactorBase* residue_degree_base,
        ZetaBfResidueDegreeCache* residue_degree_cache = nullptr) noexcept;

bool class_regulator_product_for_validation(
        flint::ArbRef out,
        flint::ArbRef error_bound,
        ulong& cutoff,
        slong& work_precision,
        const Order& order,
        ulong max_cutoff,
        slong precision,
        const DiagnosticsContext* diagnostics,
        const FactorBase* residue_degree_base,
        ZetaBfResidueDegreeCache* residue_degree_cache = nullptr) noexcept;

class AnalyticClassRegulatorCache {
public:
    void configure_validation(ulong max_cutoff) noexcept {
        if (validation_max_cutoff_ != max_cutoff) {
            validation_active_ = false;
        }
        validation_enabled_ = max_cutoff != 0;
        validation_max_cutoff_ = max_cutoff;
    }

    bool validation_enabled() const noexcept {
        return validation_enabled_;
    }

    bool validation_active() const noexcept {
        return validation_active_;
    }

    // `accept_grh_residue` is set for a grh request, which accepts a
    // GRH-conditional hR: the default route then takes the Belabas-Friedman
    // residue instead of the quadratic L(1, chi) sum
    // (zeta_class_regulator_product_with_diagnostics).  A value computed that
    // way is not reused for a call without it, which keeps the unconditional
    // route for proven requests; an unconditional value serves both.
    bool ensure(const Order& order,
                slong precision,
                const DiagnosticsContext* diagnostics = nullptr,
                const FactorBase* residue_degree_base = nullptr,
                bool cache_bf_residue_degrees = false,
                bool accept_grh_residue = false) noexcept {
        reset_for_order_if_needed_(order);
        index_one_active_ = false;
        if (validation_enabled_ && order.degree() > 2 &&
            ensure_validation(
                    order, validation_max_cutoff_, precision,
                    diagnostics, residue_degree_base)) {
            return true;
        }
        validation_active_ = false;
        // The flag changes the route where the default route has the
        // quadratic L(1, chi) sum, and in every degree-two field, whose grh
        // value takes the cutoff of the validation target instead of the
        // precision-target one (zeta_residue_impl); elsewhere the value is
        // the same either way, so it is recorded without the flag and
        // serves every call.
        const bool route_accepts_grh_residue =
                accept_grh_residue &&
                (order.degree() == 2 ||
                 zeta_unconditional_route_available(order));
        const bool value_serves_request =
                accept_grh_residue || value_unconditional_ ||
                !value_accept_grh_residue_;
        if (valid_ > 0 && precision_ >= precision && value_serves_request) {
            return true;
        }
        if (valid_ < 0 && precision_ == precision &&
            value_accept_grh_residue_ == route_accepts_grh_residue) {
            return false;
        }

        // In degree two a grh value needs only a log radius below
        // (1/2) log 2 (the validation target, zeta_residue_impl).  The
        // coarse index-one value cached at this precision
        // (ensure_index_one) is a Belabas-Friedman enclosure of hR under
        // GRH with total log radius below 1/4 (Belabas-Friedman 2015,
        // Theorem 7, with the numerical radius included), so it meets that
        // target and is taken instead of a second evaluation; its audit
        // is the value's audit.  decline_index_one_reuse() turns this off
        // for the order, after which the default route is computed.
        if (route_accepts_grh_residue && order.degree() == 2 &&
            !index_one_reuse_declined_ && index_one_valid_ > 0 &&
            index_one_precision_ == precision) {
            flint::arb_set(flint::ArbRef(value_),
                           flint::ArbConstRef(index_one_value_));
            copy_bf_audit_(value_bf_audit_, index_one_audit_);
            value_bf_audit_valid_ = true;
            value_unconditional_ = false;
            value_accept_grh_residue_ = true;
            value_reuses_index_one_ = true;
            precision_ = precision;
            valid_ = 1;
            return true;
        }

        // The value offered by the proven certify step at this precision
        // (offer_default_value) is the one the call below would compute:
        // the same function on the same order data at the same precision,
        // without accept_grh_residue and without the residue-degree cache,
        // in degree two, where the residue-degree base does not change the
        // value.  It is taken instead, with its route flag and audit.
        if (offered_valid_ && offered_precision_ == precision &&
            !accept_grh_residue && !cache_bf_residue_degrees &&
            order.degree() == 2) {
            value_.swap(offered_value_);
            value_unconditional_ = offered_unconditional_;
            value_bf_audit_valid_ = !offered_unconditional_;
            if (value_bf_audit_valid_) {
                copy_bf_audit_(value_bf_audit_, offered_bf_audit_);
            }
            value_reuses_index_one_ = false;
            value_accept_grh_residue_ = false;
            precision_ = precision;
            valid_ = 1;
            offered_valid_ = false;
            SILEX_PROFILE_EVENT(
                    diagnostics, DiagnosticsModule::unit_group,
                    "unit_group.analytic_class_regulator_cache."
                    "offered_certify_value_taken");
            return true;
        }

        value_unconditional_ = false;
        value_bf_audit_valid_ = false;
        value_reuses_index_one_ = false;
        value_accept_grh_residue_ = route_accepts_grh_residue;
        // A grh request shares this order's cache with ensure_index_one,
        // which fills it over the same primes, so the default-route
        // Belabas-Friedman sum reuses its residue degrees and linear-factor
        // counts instead of recomputing them; both are exact per prime, so
        // the value is the same.
        const bool use_residue_degree_cache =
                cache_bf_residue_degrees || accept_grh_residue;
        valid_ = analytic_class_regulator_product_for_validation(
                         flint::ArbRef(value_), order, precision, diagnostics,
                         residue_degree_base,
                         use_residue_degree_cache ? &bf_residue_degree_cache_
                                                  : nullptr,
                         &value_unconditional_, &value_bf_audit_,
                         accept_grh_residue)
                ? 1
                : -1;
        value_bf_audit_valid_ = valid_ > 0 && !value_unconditional_ &&
                                order.degree() > 1;
        precision_ = precision;
        return valid_ > 0;
    }

    // Offers the hR that the proven certify step evaluated for `order` at
    // `precision` (ClassGroupCertificationAccess::
    // try_certify_class_unit_with_zeta): `value`, its route flag
    // `unconditional` and, when that is false, its audit `bf_audit`.  The
    // caller must pass the result of
    // zeta_class_regulator_product_with_diagnostics on an order with the
    // same data as `order` at `precision`, with no residue-degree base or
    // cache and without accept_grh_residue.  The next ensure() that would
    // compute that same value takes it instead of evaluating it again: one
    // at `precision`, without accept_grh_residue and without the
    // residue-degree cache, in degree two, that no cached value or cached
    // failure serves.  The residue-degree base that ensure() passes does not
    // change the value there: bf_prime_residue_degrees_ui reads it only
    // where the defining polynomial does not give the residue degrees of a
    // prime, and gives the same degrees, whose list has a single order in
    // degree two ([1, 1], [2] or [1]).  Nothing else reads the offer; it is
    // dropped when ensure() takes it or the order changes, and replaced by
    // the next offer.  Other degrees are not kept.
    void offer_default_value(const Order& order,
                             flint::ArbConstRef value,
                             bool unconditional,
                             const ZetaBfRouteAudit& bf_audit,
                             slong precision) noexcept {
        reset_for_order_if_needed_(order);
        offered_valid_ = false;
        if (precision <= 0 || order.degree() != 2) {
            return;
        }
        flint::arb_set(flint::ArbRef(offered_value_), value);
        offered_unconditional_ = unconditional;
        if (!unconditional) {
            copy_bf_audit_(offered_bf_audit_, bf_audit);
        }
        offered_precision_ = precision;
        offered_valid_ = true;
    }

    void seed(const Order& order,
              flint::ArbConstRef value,
              slong precision) noexcept {
        seed_order_(order);
        flint::arb_set(flint::ArbRef(value_), value);
        precision_ = precision;
        valid_ = 1;
        // A seeded value (a Belabas-Friedman audit or a route estimate) is
        // never an unconditional hR, and carries no default-route audit.
        // It serves every later request, as it is not a default-route
        // value that a call without accept_grh_residue would recompute.
        value_unconditional_ = false;
        value_bf_audit_valid_ = false;
        value_reuses_index_one_ = false;
        value_accept_grh_residue_ = false;
        validation_active_ = false;
        index_one_active_ = false;
    }

    flint::ArbConstRef value() const noexcept {
        if (validation_active_) {
            return flint::ArbConstRef(validation_value_);
        }
        if (index_one_active_) {
            return index_one_refined_selected_
                    ? flint::ArbConstRef(index_one_refined_value_)
                    : flint::ArbConstRef(index_one_value_);
        }
        return flint::ArbConstRef(value_);
    }

    // True only when value() is an unconditional hR: degree one or the
    // quadratic L(1, chi) route.  Belabas-Friedman values, including the
    // validation enclosure, assume GRH and report false.
    bool value_unconditional() const noexcept {
        return !validation_active_ && !index_one_active_ && valid_ > 0 &&
               value_unconditional_;
    }

    // The Belabas-Friedman audit data of value() when it came from the
    // default zeta route's Belabas-Friedman fallback or from the grh
    // index-one value (not the validation enclosure, not a seeded value);
    // nullptr otherwise.
    const ZetaBfRouteAudit* value_bf_audit() const noexcept {
        if (validation_active_) {
            return nullptr;
        }
        if (index_one_active_) {
            return index_one_refined_selected_ ? &index_one_refined_audit_
                                               : &index_one_audit_;
        }
        return valid_ > 0 && value_bf_audit_valid_ ? &value_bf_audit_
                                                   : nullptr;
    }

    // True only when value() is the coarse index-one value that ensure()
    // took as a degree-two grh value instead of the default route's.
    bool value_reuses_index_one() const noexcept {
        return !validation_active_ && !index_one_active_ && valid_ > 0 &&
               value_reuses_index_one_;
    }

    // Stops ensure() from taking the coarse index-one value for this order
    // and drops that value if it is the cached one, so the next ensure()
    // computes the default route's value.  The grh index bound calls it
    // when the coarse value gives no bound, so that every failure comes
    // from the default value (analytic_index_bound_for_validation).
    void decline_index_one_reuse() noexcept {
        if (value_reuses_index_one_) {
            valid_ = 0;
            value_reuses_index_one_ = false;
            value_bf_audit_valid_ = false;
        }
        index_one_reuse_declined_ = true;
    }

    // Makes value() the grh index-one hR, a Belabas-Friedman value whose
    // log radius is below 1/4 (index_one_class_regulator_product_for_
    // validation), and returns true; the next ensure() or seed() switches
    // back to the default value.  Returns false, leaving value() as it is,
    // when the validation enclosure is enabled, when the default value is
    // already cached at `precision` or more (it is at least as narrow, or,
    // for a degree-two grh value, which takes the validation target, its
    // log radius is below (1/2) log 2, still enough to recognize index
    // one; there it is usually this coarse value itself, see ensure), or
    // when the index-one value is unavailable (degree one, or no cutoff up
    // to the default maximum reaches 1/4).  The caller must
    // use the default value from ensure() for anything other than
    // recognizing index one, the coarse index bound B that schedules the
    // refined value, and the grh validation index bound when its
    // enclosure of h_cand R_cand / hR holds a single integer or its least
    // integer is at least 2 (the coarse bound B is kept; B bounds the index
    // under GRH, so it needs no narrower value).
    bool ensure_index_one(const Order& order,
                          slong precision,
                          const DiagnosticsContext* diagnostics = nullptr,
                          const FactorBase* residue_degree_base =
                                  nullptr) noexcept {
        reset_for_order_if_needed_(order);
        index_one_active_ = false;
        if (validation_enabled_ || precision <= 0 ||
            (valid_ > 0 && precision_ >= precision)) {
            return false;
        }
        if (index_one_valid_ == 0 || index_one_precision_ != precision) {
            index_one_precision_ = precision;
            index_one_valid_ =
                    index_one_class_regulator_product_for_validation(
                            flint::ArbRef(index_one_value_),
                            index_one_audit_, order, precision, diagnostics,
                            residue_degree_base, &bf_residue_degree_cache_)
                    ? 1
                    : -1;
        }
        if (index_one_valid_ <= 0) {
            return false;
        }
        validation_active_ = false;
        index_one_active_ = true;
        index_one_refined_selected_ = false;
        return true;
    }

    // As ensure_index_one, with a narrower Belabas-Friedman value: log
    // radius below 1/`log_radius_denominator`, a denominator above 4.  It
    // has its own slot, so the coarse value stays cached; a slot value at
    // the same precision and a denominator at least as large (no wider)
    // serves the call.  value() then is that value until the next
    // ensure(), seed(), ensure_index_one() or ensure_validation().  The
    // grh index bound uses it only when its index enclosure holds a single
    // integer (analytic_index_bound_for_validation).
    bool ensure_index_one_refined(const Order& order,
                                  slong precision,
                                  ulong log_radius_denominator,
                                  const DiagnosticsContext* diagnostics =
                                          nullptr,
                                  const FactorBase* residue_degree_base =
                                          nullptr) noexcept {
        reset_for_order_if_needed_(order);
        index_one_active_ = false;
        if (validation_enabled_ || precision <= 0 ||
            log_radius_denominator <= kZetaBfIndexOneLogRadiusDenominator ||
            (valid_ > 0 && precision_ >= precision)) {
            return false;
        }
        if (!index_one_refined_slot_serves_(precision,
                                            log_radius_denominator)) {
            index_one_refined_precision_ = precision;
            index_one_refined_denominator_ = log_radius_denominator;
            // A failure that the coarse value's audit already proves is
            // recorded without the scan (zeta_bf_index_one_target_
            // unreachable); the slot then holds the same failure the
            // scan would give.
            if (index_one_valid_ > 0 && index_one_precision_ == precision &&
                zeta_bf_index_one_target_unreachable(
                        order, index_one_audit_, log_radius_denominator,
                        diagnostics)) {
                index_one_refined_valid_ = -1;
            } else {
                index_one_refined_valid_ =
                        index_one_class_regulator_product_for_validation(
                                flint::ArbRef(index_one_refined_value_),
                                index_one_refined_audit_, order, precision,
                                diagnostics, residue_degree_base,
                                &bf_residue_degree_cache_,
                                log_radius_denominator)
                        ? 1
                        : -1;
            }
        }
        if (index_one_refined_valid_ <= 0) {
            return false;
        }
        validation_active_ = false;
        index_one_active_ = true;
        index_one_refined_selected_ = true;
        return true;
    }

    // Whether ensure_index_one_refined(order, precision,
    // log_radius_denominator, diagnostics) would compute the refined value
    // by a scan.  False when that call returns without one: a precondition
    // fails, the slot serves the call, or the coarse value's audit proves
    // the target unreachable (zeta_bf_index_one_target_unreachable).  The
    // last failure is recorded in the slot here exactly as
    // ensure_index_one_refined records it, so that call then serves it
    // without repeating the proof.  For the cached order value() is
    // unchanged (another order resets the cache first, as there).  The grh
    // index bound skips the scan this reports when the coarse value already
    // rules out index one (refined_index_bound_for_validation).
    bool index_one_refined_needs_scan(
            const Order& order,
            slong precision,
            ulong log_radius_denominator,
            const DiagnosticsContext* diagnostics = nullptr) noexcept {
        reset_for_order_if_needed_(order);
        if (validation_enabled_ || precision <= 0 ||
            log_radius_denominator <= kZetaBfIndexOneLogRadiusDenominator ||
            (valid_ > 0 && precision_ >= precision) ||
            index_one_refined_slot_serves_(precision,
                                           log_radius_denominator)) {
            return false;
        }
        if (index_one_valid_ > 0 && index_one_precision_ == precision &&
            zeta_bf_index_one_target_unreachable(
                    order, index_one_audit_, log_radius_denominator,
                    diagnostics)) {
            index_one_refined_precision_ = precision;
            index_one_refined_denominator_ = log_radius_denominator;
            index_one_refined_valid_ = -1;
            return false;
        }
        return true;
    }

    bool ensure_validation(
            const Order& order,
            ulong max_cutoff,
            slong precision,
            const DiagnosticsContext* diagnostics,
            const FactorBase* residue_degree_base = nullptr) noexcept {
        if (max_cutoff == 0 || precision <= 0 || order.degree() <= 2) {
            return false;
        }
        reset_for_order_if_needed_(order);
        index_one_active_ = false;
        if (validation_valid_ != 0 &&
            validation_computed_max_cutoff_ == max_cutoff &&
            validation_precision_ == precision) {
            validation_active_ = validation_valid_ > 0;
            return validation_active_;
        }
        // A valid enclosure cached for this cutoff at a higher precision
        // serves the request instead of a second validation.  It is the
        // same Belabas-Friedman (GRH) enclosure of hR: the cutoff, the
        // error bound and the work-precision loop do not depend on the
        // precision, which enters only the final exp, the residue-to-hR
        // conversion and the log-radius check
        // (zeta_class_regulator_product_validation_impl), and the cached
        // enclosure passed that check at its own precision.  A failed
        // entry is reused only at its own precision.
        if (validation_valid_ > 0 &&
            validation_computed_max_cutoff_ == max_cutoff &&
            validation_precision_ > precision) {
            SILEX_PROFILE_EVENT(diagnostics, DiagnosticsModule::unit_group,
                                "unit_group.analytic_cache."
                                "validation_reused_at_higher_precision");
            validation_active_ = true;
            return true;
        }

        validation_computed_max_cutoff_ = max_cutoff;
        validation_precision_ = precision;
        validation_valid_ =
                class_regulator_product_for_validation(
                        flint::ArbRef(validation_value_),
                        flint::ArbRef(validation_error_bound_),
                        validation_cutoff_,
                        validation_work_precision_, order, max_cutoff,
                        precision, diagnostics, residue_degree_base,
                        &bf_residue_degree_cache_)
                ? 1
                : -1;
        validation_active_ = validation_valid_ > 0;
        return validation_active_;
    }

    // True when the cached validation entry is valid and was computed for
    // exactly this cutoff and precision (an entry at a higher precision
    // also serves ensure_validation() at this one, but is not reported).
    bool has_validation(ulong max_cutoff,
                              slong precision) const noexcept {
        return validation_valid_ > 0 &&
               validation_computed_max_cutoff_ == max_cutoff &&
               validation_precision_ == precision;
    }

    flint::ArbConstRef zeta_validation_value() const noexcept {
        return flint::ArbConstRef(validation_value_);
    }

    flint::ArbConstRef validation_error_bound() const noexcept {
        return flint::ArbConstRef(validation_error_bound_);
    }

    ulong validation_cutoff() const noexcept {
        return validation_cutoff_;
    }

    slong validation_work_precision() const noexcept {
        return validation_work_precision_;
    }

    bool ensure_bf_audit(const Order& order,
                         ulong max_cutoff,
                         slong precision,
                         const DiagnosticsContext* diagnostics,
                         const FactorBase* residue_degree_base = nullptr)
            noexcept {
        if (max_cutoff == 0 || precision <= 0) {
            return false;
        }
        reset_for_order_if_needed_(order);
        if (bf_valid_ != 0 && bf_max_cutoff_ == max_cutoff &&
            bf_precision_ == precision) {
            return bf_valid_ > 0;
        }

        bf_max_cutoff_ = max_cutoff;
        bf_precision_ = precision;
        bf_valid_ = bf_class_regulator_product_for_validation(
                            flint::ArbRef(bf_value_),
                            flint::ArbRef(bf_error_bound_), bf_cutoff_,
                            bf_work_precision_, order, max_cutoff, precision,
                            diagnostics, residue_degree_base,
                            &bf_residue_degree_cache_)
                ? 1
                : -1;
        return bf_valid_ > 0;
    }

    bool has_bf_audit(ulong max_cutoff, slong precision) const noexcept {
        return bf_valid_ > 0 && bf_max_cutoff_ == max_cutoff &&
               bf_precision_ == precision;
    }

    flint::ArbConstRef bf_value() const noexcept {
        return flint::ArbConstRef(bf_value_);
    }

    flint::ArbConstRef bf_error_bound() const noexcept {
        return flint::ArbConstRef(bf_error_bound_);
    }

    bool seed_bf_residue_degree_cache(
            const Order& order,
            const ZetaBfResidueDegreeCache& source,
            const DiagnosticsContext* diagnostics) noexcept {
        if (source.entries.empty() || source.residue_degrees.empty()) {
            return false;
        }
        ulong previous_prime = 0;
        for (const ZetaBfResidueDegreeCacheEntry& entry : source.entries) {
            if (entry.p <= previous_prime || entry.length == 0 ||
                entry.offset > source.residue_degrees.size() ||
                entry.length >
                        source.residue_degrees.size() - entry.offset) {
                return false;
            }
            previous_prime = entry.p;
            for (std::size_t i = 0; i < entry.length; ++i) {
                const slong degree = source.residue_degrees[entry.offset + i];
                if (degree <= 0 || degree > order.degree()) {
                    return false;
                }
            }
        }
        previous_prime = 0;
        for (const ZetaBfLinearFactorCountEntry& entry :
             source.linear_factor_counts) {
            if (entry.p <= previous_prime || entry.count < 0 ||
                entry.count > order.degree()) {
                return false;
            }
            previous_prime = entry.p;
        }
        reset_for_order_if_needed_(order);
        bf_residue_degree_cache_ = source;
        bf_residue_degree_cache_.lookup_hint = 0;
        bf_residue_degree_cache_.linear_factor_count_hint = 0;
        bf_valid_ = 0;
        validation_valid_ = 0;
        validation_active_ = false;
        index_one_valid_ = 0;
        index_one_refined_valid_ = 0;
        index_one_active_ = false;
        SILEX_PROFILE_EVENT(
                diagnostics, DiagnosticsModule::unit_group,
                "unit_group.validation_analytic_index_bound."
                "prime_cache_from_relation_factor_base_plan");
        return true;
    }

    ulong bf_cutoff() const noexcept {
        return bf_cutoff_;
    }

    slong bf_work_precision() const noexcept {
        return bf_work_precision_;
    }

private:
    flint::Arb value_;
    slong precision_ = 0;
    int valid_ = 0;
    bool value_unconditional_ = false;
    // Whether value_ came from a call with accept_grh_residue (see ensure).
    bool value_accept_grh_residue_ = false;
    ZetaBfRouteAudit value_bf_audit_;
    bool value_bf_audit_valid_ = false;
    // Whether value_ is the coarse index-one value (see ensure), and
    // whether ensure() may take it for this order.
    bool value_reuses_index_one_ = false;
    bool index_one_reuse_declined_ = false;
    flint::Arb bf_value_;
    flint::Arb bf_error_bound_;
    ulong bf_cutoff_ = 0;
    ulong bf_max_cutoff_ = 0;
    slong bf_precision_ = 0;
    slong bf_work_precision_ = 0;
    int bf_valid_ = 0;
    flint::Arb validation_value_;
    flint::Arb validation_error_bound_;
    ulong validation_cutoff_ = 0;
    ulong validation_max_cutoff_ = 0;
    ulong validation_computed_max_cutoff_ = 0;
    slong validation_precision_ = 0;
    slong validation_work_precision_ = 0;
    int validation_valid_ = 0;
    bool validation_enabled_ = false;
    bool validation_active_ = false;
    flint::Arb index_one_value_;
    ZetaBfRouteAudit index_one_audit_;
    slong index_one_precision_ = 0;
    int index_one_valid_ = 0;
    bool index_one_active_ = false;
    // The ensure_index_one_refined slot; index_one_active_ with
    // index_one_refined_selected_ makes it value().
    flint::Arb index_one_refined_value_;
    ZetaBfRouteAudit index_one_refined_audit_;
    slong index_one_refined_precision_ = 0;
    ulong index_one_refined_denominator_ = 0;
    int index_one_refined_valid_ = 0;
    bool index_one_refined_selected_ = false;
    ZetaBfResidueDegreeCache bf_residue_degree_cache_;
    Order bf_residue_degree_cache_order_;
    bool bf_residue_degree_cache_has_order_ = false;
    // The offer_default_value slot.
    flint::Arb offered_value_;
    ZetaBfRouteAudit offered_bf_audit_;
    slong offered_precision_ = 0;
    bool offered_unconditional_ = false;
    bool offered_valid_ = false;

    // Whether the ensure_index_one_refined slot serves a call at
    // `precision` and `log_radius_denominator`: a value at a denominator at
    // least as large (no wider), or a failure at the same denominator.
    bool index_one_refined_slot_serves_(
            slong precision, ulong log_radius_denominator) const noexcept {
        return index_one_refined_valid_ != 0 &&
               index_one_refined_precision_ == precision &&
               (index_one_refined_valid_ > 0
                        ? index_one_refined_denominator_ >=
                                  log_radius_denominator
                        : index_one_refined_denominator_ ==
                                  log_radius_denominator);
    }

    static void copy_bf_audit_(ZetaBfRouteAudit& out,
                               const ZetaBfRouteAudit& in) noexcept {
        flint::arb_set(flint::ArbRef(out.error_bound),
                       flint::ArbConstRef(in.error_bound));
        out.cutoff = in.cutoff;
        out.max_cutoff = in.max_cutoff;
        out.requested_precision = in.requested_precision;
        out.work_precision = in.work_precision;
        flint::arb_set(flint::ArbRef(out.theorem7_prime_sum),
                       flint::ArbConstRef(in.theorem7_prime_sum));
        out.theorem7_log_radius_denominator =
                in.theorem7_log_radius_denominator;
    }

    void reset_for_order_if_needed_(const Order& order) noexcept {
        if (bf_residue_degree_cache_has_order_ &&
            bf_residue_degree_cache_order_.has_same_data(order)) {
            return;
        }
        seed_order_(order);
        valid_ = 0;
        bf_valid_ = 0;
        validation_valid_ = 0;
        validation_active_ = false;
        index_one_valid_ = 0;
        index_one_refined_valid_ = 0;
        index_one_active_ = false;
    }

    void seed_order_(const Order& order) noexcept {
        if (bf_residue_degree_cache_has_order_ &&
            bf_residue_degree_cache_order_.has_same_data(order)) {
            return;
        }
        bf_residue_degree_cache_.entries.clear();
        bf_residue_degree_cache_.residue_degrees.clear();
        bf_residue_degree_cache_.lookup_hint = 0;
        bf_residue_degree_cache_.linear_factor_counts.clear();
        bf_residue_degree_cache_.linear_factor_count_hint = 0;
        bf_residue_degree_cache_order_ = order;
        bf_residue_degree_cache_has_order_ = true;
        index_one_reuse_declined_ = false;
        offered_valid_ = false;
        bf_valid_ = 0;
        validation_valid_ = 0;
        validation_active_ = false;
        index_one_valid_ = 0;
        index_one_refined_valid_ = 0;
        index_one_active_ = false;
    }
};

bool class_group_order_is_one(const ClassGroupContext& class_group) noexcept;
slong initial_relation_kernel_target(slong rank,
                                     slong degree,
                                     slong lower_target) noexcept;
bool missing_unit_target_bump(slong& bump,
                              slong rank,
                              slong unit_count,
                              slong target,
                              slong max_relations) noexcept;
bool class_unit_validation_estimate(
        flint::Fmpz& index_bound,
        flint::Arb& expected_regulator,
        const OrderUnitGroup& units,
        const ClassGroupContext& class_group,
        AnalyticClassRegulatorCache& analytic_cache,
        const Order& order,
        slong precision,
        bool accept_grh_generation) noexcept;
// |R| / index_bound (|R| for an index bound of one), the expected regulator
// of class_unit_validation_estimate once the index bound is known.
bool validation_expected_regulator(flint::Arb& expected_regulator,
                                   const OrderUnitGroup& units,
                                   const flint::Fmpz& index_bound,
                                   slong precision) noexcept;
bool class_unit_bf_validation_estimate(
        flint::Fmpz& index_bound,
        flint::Arb& expected_regulator,
        const OrderUnitGroup& units,
        const ClassGroupContext& class_group,
        AnalyticClassRegulatorCache& analytic_cache,
        const Order& order,
        ulong max_cutoff,
        slong precision,
        const DiagnosticsContext* diagnostics,
        bool accept_grh_generation) noexcept;
bool expected_regulator_stop(
        const OrderUnitGroup& units,
        const flint::Arb& expected_regulator,
        slong precision) noexcept;
// The grh coarse index-one test alone (the first step of the analytic
// index-one test in validation.cpp), which never computes the default hR.
// `not_index_one` means the coarse value is available, the factor base
// generation prerequisites for an integer index hold, and the candidate
// does not show index one; `unavailable` covers everything else (no coarse
// value, or no index bound from it), where the default hR decides.
enum class GrhIndexOneTest {
    unavailable,
    index_one,
    not_index_one,
};
GrhIndexOneTest grh_validation_index_one_test(
        const OrderUnitGroup& units,
        const ClassGroupContext& class_group,
        AnalyticClassRegulatorCache& analytic_cache,
        const Order& order,
        slong precision) noexcept;
// The analytic index bound of the validation loop (validation.cpp): for a
// grh request (`accept_grh_generation`) the coarse index-one value, then the
// refined value when its index enclosure holds a single integer, then the
// default hR; otherwise the default hR.
bool analytic_index_bound_for_validation(
        flint::Fmpz& index_bound,
        const OrderUnitGroup& units,
        const ClassGroupContext& class_group,
        AnalyticClassRegulatorCache& analytic_cache,
        const Order& order,
        slong precision,
        bool accept_grh_generation) noexcept;
// True when the enclosure of h_cand R_cand / hR at `precision` (the quotient
// whose upper endpoint's ceiling is the index bound) holds exactly one
// integer: the ceiling of its lower endpoint equals the floor of its upper
// endpoint.
bool validation_index_enclosure_has_single_integer(
        const OrderUnitGroup& units,
        const ClassGroupContext& class_group,
        flint::ArbConstRef analytic_class_regulator_product,
        slong precision) noexcept;
// The unit search's stop test after an improvement of a full-rank unit
// group (compute.cpp).  It takes the expected regulator once and keeps it
// in `extraction_state`; see the definition for the grh coarse retry.
void validation_stop_after_improvement(
        bool& stop,
        RelationUnitExtractionState& extraction_state,
        const OrderUnitGroup& units,
        const ClassGroupContext& class_group,
        AnalyticClassRegulatorCache& analytic_cache,
        const Order& order,
        slong precision,
        ulong validation_bf_max_cutoff,
        bool accept_grh_generation) noexcept;
bool validation_target_bump(slong& bump,
                            const ValidateRefineSummary& summary,
                            slong rank,
                            slong target,
                            slong max_relations,
                            bool requested_proven,
                            bool rank_complete) noexcept;

enum class ValidationRecomputeCause {
    initial_requested_proven,
    post_compute_initial_candidate,
    missing_candidate_units,
    validation_loop_unit_refinement,
    proven_refinement_retry,
};

// The last bounded class-relation saturation pass of grh validation that
// appended no relation and cleared no prime of h_cand, kept across the
// iterations of the class/unit loop (compute_with_relation_class_group_).
// While h_cand is exactly the recorded value, the factor base has the
// recorded number of generators and the candidate regulator is within a
// certified factor two of the recorded one, the pass is not repeated:
// saturate_candidate_class_relations_with_units replays its state instead
// (ClassGroupCertificationAccess::
// replay_unchanged_bounded_relation_saturation).  The skip is a heuristic
// over the same lattices and the same bounds (ell set, auxiliary-prime
// bound, append limit): it assumes that the pass would again append
// nothing, and that is empirical, not proven.  The pass power-tests kernel
// rows over the actual relation rows and unit generators, so appended rows
// that leave the lattices unchanged can change what it tests; and the
// factor-two regulator test proves the unit lattices equal only when one
// contains the other, which the units rebuilt in each iteration do not
// guarantee.  Identical outputs were observed on every grh row of the
// class/unit benchmark corpus.  This is a cost memo only: grh acceptance
// never rests on this saturation, which only adds relations when it finds
// them.
struct RelationSaturationMemo {
    bool valid = false;
    flint::Fmpz class_order;
    flint::Arb regulator;
    flint::Fmpz aux_bound;
    slong generator_count = 0;
    slong max_appends_per_ell = 0;
    slong attempt_limit = 0;
    // Number of passes skipped through the memo, for tests.
    slong skips = 0;

    // Deferral of the bounded pass behind relation extension, set only by
    // the grh class/unit loop.  Reference Clgp.jl:_class_unit_group
    // (lines 248-258) saturates at 2 only after an outer round whose unit
    // search did not improve the index (`isone(improved)`); its first round
    // reports no improvement (FindUnits.jl line 278, `return 1, 0`) and
    // goes straight to new relations.  Here the bounded pass is likewise
    // deferred to the next relation-extension slice, and stays deferred
    // while extension slices append relations, whether or not they lower
    // the analytic index bound.  It runs when an extension slice fails or
    // appends nothing (run_deferred_class_relation_saturation); from then on
    // every pass runs as without deferral.  When validation accepts index
    // one under grh on the relations of the last deferred pass, the pass
    // ends without running: the accepted index-one bound leaves it nothing
    // to find.  The deferral only reorders the pass and the
    // extension: the pass runs before the loop gives up when extension
    // fails for another reason, but a user-set max_relations can stop
    // extension at the relation limit, where the pass returns at once and
    // may never run before relation_search_budget_exhausted.  grh acceptance
    // never rests on this saturation.
    bool defer_until_extension_stalls = false;
    // True once a failed or empty extension has run the deferred pass, or
    // a grh acceptance at index one has ended it unrun.
    bool deferral_done = false;
    // True while a deferred pass has not been run.
    bool deferred = false;
    // The smallest index bound of the deferred passes since the last
    // extension slice, and the slice count when they were deferred.
    flint::Fmpz deferred_index_bound;
    slong deferred_extension_round = 0;
    // The relation count at the last deferral.  When grh validation reaches
    // index one with the relations unchanged since then, the pending pass
    // ends without running, and relation_saturation_status() and the
    // ell-records stay as they were at the deferral.
    slong deferred_relation_count = 0;
    // Successful relation-extension slices of the class/unit loop.
    slong extension_rounds = 0;
    // Number of deferred passes, for tests.
    slong deferrals = 0;
};

struct ValidationUnitRefreshOptions {
    RelationUnitExtractionState* relation_unit_state = nullptr;
    slong* unit_add = nullptr;
    slong* unit_improved = nullptr;
    slong rank = 0;
    ulong validation_bf_max_cutoff = 0;
    bool use_class_relation_units = false;
    bool require_source_units = false;
    // True exactly for a grh request: lets the validation estimates count
    // the GRH factor-base generation record.
    bool accept_grh_generation = false;
    // Set only by the grh class/unit loop; null runs every saturation pass.
    RelationSaturationMemo* relation_saturation_memo = nullptr;
};

// The relation-kernel unit extraction of the class/unit loop.  With
// `unread_relations_first` a full-rank `out` is first improved with the
// kernel units of the relations no candidate batch has read yet
// (improve_full_rank_class_relation_units, compute.cpp); the grh loop sets
// it after a refill that left the class order unchanged.
bool set_class_relation_units(bool& ready,
                                    slong& improved,
                                    OrderUnitGroup& out,
                                    const Order& order,
                                    const ClassGroupContext& class_group,
                                    EmbeddingContext& embeddings,
                                    AnalyticClassRegulatorCache& analytic_cache,
                                    RelationUnitExtractionState& extraction_state,
                                    slong precision,
                                    slong rank,
                                    slong outer_add,
                                    ulong validation_bf_max_cutoff,
                                    bool accept_grh_generation,
                                    bool unread_relations_first =
                                            false) noexcept;
// Floating-point unit-rank precheck of a grh unit extraction (reference
// buch2.c 2.17.3:2959-3005, compute_multiple_of_R, whose rank defect
// makes Buchall_param ask for more relations before it reads any unit,
// buch2.c:4095-4111).  True only when the double-precision rank of the log
// vectors of the relations' kernel, rank([V | L]) - rank(V) for the
// valuation rows V and the generators' log embeddings L, is below `rank`
// under the reference pivot rule (an entry counts above 2^-32,
// compute_multiple_of_R_pivot): set_class_relation_units cannot reach full
// rank from these relations, since every candidate it reads is a kernel
// unit of them.  Seeded units, a relation set without a full-rank basis or
// without extra relations, and any input the double elimination cannot
// represent or solve reliably give false, as does every internal failure:
// the extraction then runs as without the precheck.  It only skips work; a
// false true costs one relation extension (the class/unit loop runs a
// skipped extraction before taking a relation-search stall exit, and does
// not call the precheck on a round whose extraction below full rank would
// take the early rank stall, grh_small_field_early_rank_stall_due).  Generator
// logs come from `embeddings`' log cache at kUnitRankPrecheckLogPrecision.
// The extra relations are read in the order the extraction's first batch
// (`add`, its outer_add) selects them, and the count stops at full rank, so
// a set that is not short costs the logs of the basis and of a few selected
// extras, which the extraction's candidate sort reuses.
bool relation_unit_rank_short(const ClassGroupContext& class_group,
                              EmbeddingContext& embeddings,
                              const RelationUnitExtractionState&
                                      extraction_state,
                              slong rank,
                              slong add) noexcept;
// Replacement for the a priori denominator bound of add_dependent_unit
// (OrderUnitGroup::regulator_index_bound) when that bound does not fit in
// slong, the width the rational-reconstruction search takes.  Only a grh
// request supplies one.  The value is the class/unit index bound
// hR_cand / hR from class_unit_index_bound_for_improvement, which bounds
// the unit index [U:G] under GRH once the factor base generates the class
// group (see "Class groups and order units" in
// docs/reference/algorithms_and_sources.rst).  With the context pointers
// set, add_dependent_unit computes it for the current group on the first
// overflow and again after each adjoined unit; without them it uses
// `bound` as given when `usable` is set.  Every relation it finds is still
// checked exactly, so a bound that is too small only misses relations.
struct DependentUnitIndexFallback {
    const ClassGroupContext* class_group = nullptr;
    AnalyticClassRegulatorCache* analytic_cache = nullptr;
    const Order* order = nullptr;
    slong precision = 0;
    flint::Fmpz bound;
    bool computed = false;
    bool usable = false;
};

// add_dependent_unit, with `fallback` (nullable) replacing an a priori
// denominator bound that does not fit in slong.
bool add_dependent_unit(bool& changed,
                        OrderUnitGroup& group,
                        const FactoredElement& candidate,
                        EmbeddingContext& embeddings,
                        RelationUnitExtractionState& extraction_state,
                        slong precision,
                        DependentUnitIndexFallback* fallback) noexcept;

class TestHookAccess;

// Test-only override of the slack, in bits, that the incremental
// independence test adds to its target precision after an undecided ball
// (incremental_target_precision in compute.cpp); kOff means the default.
// A short slack makes the target step stay undecided, so a test can reach
// the doubling fallback.  Only detail::TestHookAccess
// (test/test_hook_access.hpp) can set it; production code only reads it.
class IncrementalTargetTestSeams {
public:
    static constexpr slong kOff = WORD_MIN;
    static slong forced_slack() noexcept {
        return forced_slack_.load(std::memory_order_relaxed);
    }

private:
    friend class TestHookAccess;
    inline static std::atomic<slong> forced_slack_{kOff};
};

// Test-only override of the relation step of the incremental independence
// test (incremental_relation_dependent in compute.cpp).  fail_reconstruction
// makes the rational reconstruction report no candidate; perturb_relation
// adds one to the reconstructed denominator m, so the relation unit is no
// longer a root of unity and the torsion check cannot pass.  Either way the
// step decides nothing and the test goes on as without it.  Only
// detail::TestHookAccess (test/test_hook_access.hpp) can set it; production
// code only reads it.
class IncrementalRelationTestSeams {
public:
    enum class Mode : int { off, fail_reconstruction, perturb_relation };
    static Mode forced_mode() noexcept {
        return forced_mode_.load(std::memory_order_relaxed);
    }

private:
    friend class TestHookAccess;
    inline static std::atomic<Mode> forced_mode_{Mode::off};
};

// The partial unit basis of the relation-unit search before it reaches full
// rank: the reference `add_unit!` over `_isindependent` (see "Class groups
// and order units" in docs/reference/algorithms_and_sources.rst).  A
// candidate is kept when compact_independent's rule shows it independent of
// the units already kept.  add_independent_unit first tries that rule on an
// incremental enclosure of the Gram determinant, with compact_independent's
// precision doubling and cap (and a target precision between two doublings
// after an undecided ball), and hands the candidate to
// compact_independent, unchanged, whenever the incremental test does not
// decide; see the soundness note in compute.cpp.  On an undecided ball it
// also tries to prove the candidate dependent by a relation whose unit
// passes the torsion test of unit_candidate_torsion_status (soundness note
// at incremental_relation_dependent).  Wherever
// compact_independent decides, the decision is the same.  A candidate it
// dropped at the cap, or after a failed logarithmic embedding, may now be
// decided at higher precision (both need about 2^20 bits).
struct IncrementalUnitContext {
    const NumberField* field = nullptr;
    slong target_rank = 0;
    std::vector<FactoredElement> units;
    bool full_rank = false;

    // Cost memo of the incremental test at one working precision, never a
    // decision by itself.  rows[i] encloses the product-mode log embedding
    // of units[i].  When gram_units equals the number of kept units,
    // gram_inverse and gram_determinant enclose the inverse and the
    // determinant of the Gram matrix of those rows.  gram_bordered marks
    // enclosures that incremental_gram_bordered_inverse extended after an
    // accepted unit, not recomputed from the rows; add_independent_unit
    // recomputes them before handing a candidate to compact_independent.
    struct LogState {
        slong precision = 0;
        std::vector<flint::ArbVec> rows;
        flint::ArbMat gram_inverse{0, 0};
        flint::Arb gram_determinant;
        slong gram_units = -1;
        bool gram_bordered = false;
    };
    // One state per working precision the incremental test has tried.
    std::vector<LogState> log_states;
    // Cost hint, never a decision: the working precision at which the
    // incremental test last decided a candidate dependent, or zero.  The
    // next candidate tries that precision first (see
    // incremental_independence in compute.cpp).
    slong reject_precision = 0;

    // For tests: candidates the incremental test decided, candidates
    // passed to compact_independent, and, among the incremental decisions,
    // the dependent ones decided by a verified relation
    // (incremental_relation_dependent in compute.cpp).
    slong incremental_decisions = 0;
    slong fallback_decisions = 0;
    slong relation_decisions = 0;

    // Not owned; null for none.  When set, the log rows of the incremental
    // test and of its compact_independent fallback go through this memo
    // (see FactoredLogMemo), which only returns rows a fresh call would
    // compute, so the decisions are unchanged.
    FactoredLogMemo* log_memo = nullptr;

    bool define(const NumberField& parent, slong rank) noexcept;
    // Appends `candidate` to `units` when it is independent of them and
    // sets `changed`.  An undecided or failed independence test leaves
    // `units` unchanged and returns true, as before.  Returns false on an
    // undefined context, a full-rank context, a non-positive precision, a
    // candidate from another field, or when copying the candidate fails.
    bool add_independent_unit(bool& changed,
                              const FactoredElement& candidate,
                              EmbeddingContext& embeddings,
                              slong precision,
                              const DiagnosticsContext* diagnostics) noexcept;
};

// Extends enclosures `inverse` of G^{-1} and `determinant` of det(G), for
// the Gram matrix G of k rows, to the Gram matrix of those rows and one more
// row v, given enclosures `inverse_projection` of G^{-1} L v and
// `complement` of the Schur complement v.v - (L v)^T G^{-1} L v (L the k
// rows).  The bordered inverse and the determinant det(G) times the
// complement land in `inverse_out` and `determinant_out`; see the
// soundness note in compute.cpp.  Returns false, leaving the outputs
// unspecified, unless the complement and determinant balls are positive,
// the shapes agree and every output entry is finite.
bool incremental_gram_bordered_inverse(flint::ArbMat& inverse_out,
                                       flint::Arb& determinant_out,
                                       const flint::ArbMat& inverse,
                                       const flint::Arb& determinant,
                                       const flint::ArbVec& inverse_projection,
                                       const flint::Arb& complement,
                                       slong precision) noexcept;

bool recompute_units_from_class_context(OrderUnitGroup& units,
                                        const Order& order,
                                        const ClassGroupContext& class_group,
                                        EmbeddingContext& embeddings,
                                        AnalyticClassRegulatorCache&
                                                analytic_cache,
                                        bool prove_index_bound,
                                        ValidationRecomputeCause cause,
                                        slong precision,
                                        const ValidationUnitRefreshOptions&
                                                refresh_options = {}) noexcept;
// The relation-saturation pass of class/unit validation against
// `index_bound`, a bound on h_cand / h.  With `index_bound_is_exact` it is
// the exact imaginary-quadratic index, which counts as unconditional only
// when factor-base generation is verified up to the required bound.
// A non-null `memo` lets the bounded pass (inexact `index_bound`) be
// skipped and replayed as described at RelationSaturationMemo.
bool saturate_candidate_class_relations_with_units(
        bool& changed,
        ClassGroupContext& class_group,
        const OrderUnitGroup& units,
        const ClassGroupComputeOptions& options,
        flint::FmpzConstRef index_bound,
        bool index_bound_is_exact,
        RelationSaturationMemo* memo = nullptr) noexcept;
// Runs the bounded pass that `memo` deferred (see
// RelationSaturationMemo::defer_until_extension_stalls) and ends the
// deferral when the class/unit loop's relation extension failed or added
// nothing.  `changed` is false, and nothing runs, when no pass is pending.
bool run_deferred_class_relation_saturation(
        bool& changed,
        ClassGroupContext& class_group,
        const OrderUnitGroup& units,
        const ClassGroupComputeOptions& options,
        RelationSaturationMemo& memo) noexcept;
bool complete_requested_proven_relation_saturation(
        ClassGroupContext& class_group,
        OrderUnitGroup& units,
        const Order& order,
        const ClassGroupComputeOptions& options,
        AnalyticClassRegulatorCache& analytic_cache,
        slong precision) noexcept;
bool try_validate_refine_loop(ClassGroupContext& class_group,
                              OrderUnitGroup& units,
                              OrderUnitGroup& scratch_units,
                              const Order& order,
                              const ClassGroupComputeOptions& options,
                              EmbeddingContext& embeddings,
                              AnalyticClassRegulatorCache& analytic_cache,
                              ValidateRefineSummary& summary,
                              slong precision,
                              bool units_from_current_class_context,
                              const ValidationUnitRefreshOptions&
                                      refresh_options = {}) noexcept;
bool try_validate_refine_extra_pass(slong& extra_passes_done,
                                    ClassGroupContext& class_group,
                                    OrderUnitGroup& units,
                                    OrderUnitGroup& scratch_units,
                                    const Order& order,
                                    const ClassGroupComputeOptions& options,
                                    EmbeddingContext& embeddings,
                                    AnalyticClassRegulatorCache& analytic_cache,
                                    ValidateRefineSummary& summary,
                                    slong precision,
                                    bool units_from_current_class_context,
                                    const ValidationUnitRefreshOptions&
                                            refresh_options = {}) noexcept;

// Defined in compute.cpp; declared here for tests that pin their behaviour.
bool round_arb_approx_fmpz(flint::FmpzRef out, const arb_struct* value,
                           slong precision) noexcept;
// Sets *unchanged (when given) true when it returns true with `values`
// unchanged because a reduced value does not fit word-size exponents.
bool apply_unit_reduction(std::vector<FactoredElement>& values,
                          const OrderUnitGroup& group,
                          const flint::FmpzMat& coefficients,
                          bool* unchanged = nullptr) noexcept;
bool unknown_saturation_at_two(
        bool& validated,
        bool& presentation_rebuilt,
        RelationUnitExtractionState& extraction_state,
        ValidateRefineSummary& summary,
        ClassGroupContext& class_group,
        OrderUnitGroup& units,
        EmbeddingContext& embeddings,
        AnalyticClassRegulatorCache& analytic_cache,
        const Order& order,
        slong expected_rank,
        slong precision,
        const DiagnosticsContext* diagnostics,
        bool accept_grh_generation) noexcept;
bool unknown_small_index_saturation(
        bool& validated,
        bool& attempted,
        RelationUnitExtractionState& extraction_state,
        ValidateRefineSummary& summary,
        ClassGroupContext& class_group,
        OrderUnitGroup& units,
        EmbeddingContext& embeddings,
        AnalyticClassRegulatorCache& analytic_cache,
        const Order& order,
        slong expected_rank,
        slong precision,
        const DiagnosticsContext* diagnostics,
        bool accept_grh_generation,
        bool entered_after_rebuilt_presentation) noexcept;

}  // namespace detail

}  // namespace silex
