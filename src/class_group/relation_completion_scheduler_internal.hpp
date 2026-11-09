#pragma once

#include <silex/class_group.hpp>

#include <vector>

namespace silex::detail {

struct CyclotomicGaloisImages;

struct SubfactorBaseSchedule {
    std::vector<slong> permutation;
    std::vector<slong> subfactor_base;
    std::vector<char> excluded_indices;
    // galois_orbit_labels[i] is the smallest factor-base index in the orbit
    // of prime i under the field automorphisms (reference buch2.c 2.17.3,
    // FB_aut_perm lines 197-247, F->minidx).  Empty when no automorphism
    // data is in use; the ideal lists are then not trimmed.
    std::vector<slong> galois_orbit_labels;
    slong dependency_growth_threshold = 0;
    slong dependency_rotation_threshold = 0;
};

struct RelationCompletionState {
    slong need = 0;
    slong old_need = 0;
    slong dependent_trials = 0;
    slong subfactor_base_trials = 0;
};

namespace relation_search {

inline constexpr slong kRelationSurplus = 5;

enum class RelationNeedReason {
    none,
    class_relation_defect,
    relation_kernel_unit_defect
};

struct RelationNeedDecision {
    slong need = 0;
    slong class_relation_defect = 0;
    slong relation_kernel_unit_defect = 0;
    bool goal_reached = false;
    RelationNeedReason reason = RelationNeedReason::none;
};

enum class SubfactorBaseChange {
    rotate,
    increase
};

enum class SubfactorBaseAdvanceDecision {
    ready,
    request_guarded_factor_base_rebuild,
    request_factor_base_rebuild_to_limit,
    increase_failed,
    rotation_failed
};

bool build_initial_subfactor_base(
        SubfactorBaseSchedule& schedule,
        const FactorBase& base,
        flint::FmpzConstRef product_bound) noexcept;

// Sets schedule.galois_orbit_labels from the automorphisms in `images`
// (reference buch2.c 2.17.3, FB_aut_perm lines 197-247): sigma(P_j) is the
// prime P_l above the same rational prime, with the same ramification index
// and residue degree, that contains sigma of every Z-basis element of P_j
// (sigma(P_j) is maximal, so containment is equality).  A prime whose image
// is not in the factor base keeps its own orbit.  Leaves the labels empty
// when `images` is unavailable or acts on a different order.  Fails only
// when an exact step fails.
bool build_factor_base_galois_orbit_labels(
        SubfactorBaseSchedule& schedule,
        const FactorBase& base,
        const CyclotomicGaloisImages& images) noexcept;

// Keeps the first index of `indices` in each Galois orbit, in list order
// (reference buch2.c 2.17.3, trim_list lines 3640-3653).  Does nothing
// when schedule.galois_orbit_labels is empty.
void trim_to_galois_orbit_representatives(
        std::vector<slong>& indices,
        const SubfactorBaseSchedule& schedule) noexcept;

bool subfactor_base_index_is_excluded(
        const SubfactorBaseSchedule& schedule,
        slong index) noexcept;

bool change_subfactor_base(
        SubfactorBaseSchedule& schedule,
        const FactorBase& base,
        const std::vector<slong>& useful,
        SubfactorBaseChange change) noexcept;

SubfactorBaseAdvanceDecision advance_subfactor_base_schedule(
        SubfactorBaseSchedule& schedule,
        RelationCompletionState& completion,
        const FactorBase& base,
        const std::vector<slong>& useful,
        bool guarded_rebuild_available,
        bool rebuild_to_limit_available) noexcept;

bool compute_relation_need(
        RelationNeedDecision& decision,
        ClassGroupContext& context,
        const FactorBase& base,
        slong target_relation_kernel_units) noexcept;

bool relation_kernel_unit_target(
        slong& target,
        const Order& order,
        const ClassGroupRelationOptions& options) noexcept;

void update_relation_need(RelationCompletionState& completion,
                          slong next_need) noexcept;

slong relation_collection_target_count(
        const ClassGroupContext& context,
        const ClassGroupRelationOptions& options,
        const RelationCompletionState& completion) noexcept;

}  // namespace relation_search
}  // namespace silex::detail
