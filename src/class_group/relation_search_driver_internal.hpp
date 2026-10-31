#pragma once

#include "class_group_storage_internal.hpp"

#include <atomic>
#include <vector>

namespace silex::detail::relation_search {

struct NormPrefilter;

inline constexpr slong kAnalyticFinishInitialPrecision = 160;

using RelationSearchControlState = detail::RelationSearchControlState;

enum class AnalyticFinishDecision {
    incomplete,
    finished,
    old_cache_needs_more_relations,
    analytic_needs_more_relations,
    restart_factor_base,
    failed
};

void activate_finish_unit_log_rotation(
        RelationSearchControlState& route_state) noexcept;

bool build_useful_pivot_indices(
        std::vector<slong>& useful,
        ClassGroupContext& context,
        const FactorBase& base,
        const std::vector<slong>& permutation,
        slong need,
        bool finish_unit_log_rotation_active,
        slong finish_unit_log_rotation) noexcept;

AnalyticFinishDecision apply_analytic_finish_check(
        ClassGroupContext& context,
        RelationSearchControlState& route_state,
        bool& goal_reached,
        const Order& order,
        const ClassGroupRelationOptions& options,
        bool allow_rank_zero_regulator_reconstruction,
        bool factor_base_restart_available,
        HnfFinishWorkspace* finish_workspace,
        const DiagnosticsContext* diagnostics) noexcept;


AnalyticFinishDecision apply_honesty_check(
        ClassGroupContext& context,
        RelationSearchControlState& route_state,
        bool goal_reached,
        const Order& order,
        const SubfactorBaseSchedule* subfactor_base_schedule,
        flint::FmpzConstRef active_factor_base_bound,
        bool factor_base_restart_available,
        const DiagnosticsContext* diagnostics) noexcept;

bool collect_small_norm_relations(
        ClassGroupContext& context,
        const Order& order,
        NormPrefilter* norm_prefilter,
        slong target_relation_count,
        slong target_relation_kernel_units,
        const ClassGroupRelationOptions& options,
        detail::RelationAdmissionCache& cache,
        const SubfactorBaseSchedule& subfactor_base_schedule,
        RelationSearchControlState& route_state,
        slong j0,
        bool apply_multiplier_filter,
        std::vector<slong>& small_multiplier,
        bool allow_silex_ideal_lattice_input) noexcept;

bool collect_random_relations(
        ClassGroupContext& context,
        const Order& order,
        NormPrefilter* norm_prefilter,
        slong target_relation_count,
        slong target_relation_kernel_units,
        const ClassGroupRelationOptions& options,
        detail::RelationAdmissionCache& cache,
        SubfactorBaseSchedule& subfactor_base_schedule,
        RelationSearchControlState& route_state,
        bool factor_base_restart_available,
        bool factor_base_restart_to_max_available,
        const DiagnosticsContext* diagnostics) noexcept;

}  // namespace silex::detail::relation_search

namespace silex::detail {

class TestHookAccess;

// Test seams of the analytic finish's relation-subset check
// (apply_analytic_finish_check).  `disabled` turns the subset check off, so
// a test can run a proven computation on the full check alone; the counters
// record the subset checks that finished and those that fell back to the
// full check.  Only detail::TestHookAccess (test/test_hook_access.hpp) sets
// or reads them; production code reads `disabled` and increments the
// counters with relaxed atomics, and no decision reads the counters.
class AnalyticFinishSubsetSeams {
public:
    static bool disabled() noexcept {
        return disabled_.load(std::memory_order_relaxed);
    }
    static void record(bool finished) noexcept {
        counts_[finished ? 1 : 0].fetch_add(1, std::memory_order_relaxed);
    }

private:
    friend class TestHookAccess;
    inline static std::atomic<bool> disabled_{false};
    inline static std::atomic<slong> counts_[2]{};
};

// Test entry of the analytic finish; only detail::TestHookAccess
// (test/test_hook_access.hpp) can call it.
class AnalyticFinishTestEntry {
    friend class TestHookAccess;

    // The embedding context kept between analytic finish checks, refined to
    // `precision`, reused or rebuilt as the check itself would.
    static EmbeddingContext* embeddings(
            relation_search::RelationSearchControlState& route_state,
            const NumberField& field,
            slong precision) noexcept;

    // The relation-subset check alone, on the stored relations of `context`
    // with `extra_rows` relations beyond rank + unit rank, at `precision`:
    // 0 unavailable, 1 finished, 2 relation defect, 3 precision
    // inconclusive.  `quotient` is the subset quotient when one was formed.
    static int subset_check(
            flint::Arb& quotient,
            ClassGroupContext& context,
            relation_search::RelationSearchControlState& route_state,
            const Order& order,
            slong precision,
            slong extra_rows) noexcept;

    // apply_analytic_finish_check with the subset check on, with
    // `extra_rows` extra relations, whatever the requested certification.
    static relation_search::AnalyticFinishDecision check_with_subset(
            ClassGroupContext& context,
            relation_search::RelationSearchControlState& route_state,
            bool& goal_reached,
            const Order& order,
            const ClassGroupRelationOptions& options,
            HnfFinishWorkspace* finish_workspace,
            slong extra_rows) noexcept;
};

}  // namespace silex::detail
