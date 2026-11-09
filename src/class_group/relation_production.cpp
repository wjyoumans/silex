#include <silex/class_group.hpp>

#include <silex/unit.hpp>

#include "class_group_internal.hpp"
#include "relation_admission_cache_internal.hpp"
#include "relation_search_driver_internal.hpp"
#include "relation_candidate_internal.hpp"
#include "relation_factor_base_plan_internal.hpp"
#include "relation_factor_base_rebuild_internal.hpp"
#include "relation_search_internal.hpp"
#include "../order/order_internal.hpp"
#include "../order_unit/class_unit_transaction_internal.hpp"
#include "../order_unit/compute_internal.hpp"

#include <utility>
#include <vector>

namespace silex {
namespace {

// A standalone candidate is deliberately an unproven, subgroup-ready
// relation result.  Resource ceilings remain caller controls; relation-search
// scheduling is private and deterministic.  The fixed rank-zero/quadratic and
// rank-one surpluses retain the source-traced relation/unit search envelopes.
bool standalone_candidate_policy(
        detail::ClassGroupRelationOptions& out,
        const Order& order,
        const ClassGroupCandidateOptions& requested) noexcept {
    if (requested.max_candidates < 0 || requested.max_relations < 0 ||
        !detail::order_has_parented_basis(order)) {
        return false;
    }

    slong rank = -1;
    if (!unit_rank(rank, *order.parent()) || rank < 0) {
        return false;
    }

    out = detail::ClassGroupRelationOptions{};
    if (order.degree() == 2 && order.is_maximal()) {
        out.coordinate_search_radius = 4;
        out.ideal_search_radius = 2;
    } else if (order.degree() >= 3) {
        out.ideal_search_radius = 12;
    }
    constexpr slong kRankOneRelationSurplus = 5;
    out.target_relation_kernel_units = rank;
    if (rank == 0 && order.degree() == 2) {
        out.target_relation_kernel_units = 5;
    }
    if (rank == 1 && order.degree() != 3) {
        out.target_relation_kernel_units += kRankOneRelationSurplus;
    }
    out.max_candidates = requested.max_candidates;
    out.max_relations = requested.max_relations;
    out.requested_certification = CertificationMode::unknown;
    out.diagnostics = requested.diagnostics;
    return true;
}

// Switches the relation-completion prepass of a proven degree-4 Galois
// order to the Galois-orbit search (see
// ClassGroupContext::run_relation_production_prepass_route_): finds the
// automorphisms of `order` into `images` on first use, sets the orbit labels
// of `schedule` from them and hands them to the relation search's
// Galois-image step.  An order whose automorphisms are not all found, or
// whose orbit labels cannot be built, keeps the plain prepass (the labels
// stay empty and no images are set); that is not a failure.  Fails only
// when the relation search cannot take the images.
bool activate_proven_galois_images(ClassGroupContext& context,
                                   detail::SubfactorBaseSchedule& schedule,
                                   const FactorBase& base,
                                   const Order& order,
                                   detail::CyclotomicGaloisImages& images,
                                   const DiagnosticsContext* diagnostics)
        noexcept {
    if (!images.initialized &&
        !detail::prepare_field_automorphism_images(images, order)) {
        images.clear();
        images.initialized = true;
    }
    if (!images.available ||
        static_cast<slong>(images.image_matrices.size()) !=
                order.degree() - 1) {
        return true;
    }
    if (!detail::relation_search::build_factor_base_galois_orbit_labels(
                schedule, base, images)) {
        schedule.galois_orbit_labels.clear();
        return true;
    }
    if (schedule.galois_orbit_labels.empty()) {
        return true;
    }
    if (!detail::ClassGroupRelationSearchAccess::
                set_small_field_galois_images(context, &images)) {
        schedule.galois_orbit_labels.clear();
        return false;
    }
    SILEX_PROFILE_EVENT(diagnostics, DiagnosticsModule::class_group,
                        "class_group.proven_galois_crossover");
    return true;
}

}  // namespace

namespace detail::relation_search {
}  // namespace detail::relation_search

using namespace detail::relation_search;

bool ClassGroupContext::run_relation_production_route_(
        const Order& order,
        flint::FmpzConstRef factor_base_bound,
        const detail::ClassGroupRelationOptions& options,
        bool emit_norm_prefilter_profile_event) noexcept {
    (void) emit_norm_prefilter_profile_event;
    const SpecializedRelationBackendStatus quadratic_status =
            run_maximal_imaginary_quadratic_relation_backend_(
                    order, factor_base_bound, options);
    if (quadratic_status ==
        SpecializedRelationBackendStatus::succeeded) {
        return true;
    }
    if (quadratic_status == SpecializedRelationBackendStatus::failed) {
        return false;
    }
    return run_relation_search_route_(order, factor_base_bound, options,
                                    emit_norm_prefilter_profile_event, false);
}

bool ClassGroupContext::run_relation_production_prepass_route_(
        const Order& order,
        flint::FmpzConstRef factor_base_bound,
        const detail::ClassGroupRelationOptions& options,
        bool emit_norm_prefilter_profile_event) noexcept {
    (void) emit_norm_prefilter_profile_event;
    const DiagnosticsContext* active_diagnostics =
            options.diagnostics != nullptr ? options.diagnostics : diagnostics_;
    SILEX_PROFILE_SCOPE(active_diagnostics, DiagnosticsModule::class_group,
                        "class_group.relation_completion_prepass_route");
    SILEX_LOG(active_diagnostics, DiagnosticsModule::class_group,
              LogLevel::detail,
              "relation_completion relation prepass using native FLINT-backed "
              "relation primitives");
    if (private_storage_ == nullptr) {
        return false;
    }
    // The automorphism storage of a proven degree-4 Galois order
    // (ClassUnitTransactionContext::proven_prepass_galois_images, set by
    // compute_class_unit_transaction), used only after the finish loop
    // below has stalled (kProvenGaloisImageStallStart).  Reference buch2.c
    // 2.17.3 on a field with automorphisms: Buchall_param trims the ideal
    // lists of small_norm and rnd_rel to one prime per Galois orbit
    // (trim_list, lines 3640-3653; the orbits from FB_aut_perm, lines
    // 197-247), and add_rel (lines 2380-2410) adds the images of every
    // relation it stores.  Only the relation set changes; nothing that
    // certifies the result does.
    struct ProvenGaloisImageGuard {
        ClassGroupContext& context;
        ~ProvenGaloisImageGuard() noexcept {
            static_cast<void>(detail::ClassGroupRelationSearchAccess::
                                      set_small_field_galois_images(
                                              context, nullptr));
        }
    } proven_galois_image_guard{*this};
    detail::CyclotomicGaloisImages* const proven_galois_images =
            class_unit_transaction_context_ != nullptr &&
                    detail::ClassUnitTransactionAccess::proven_run(*this)
            ? class_unit_transaction_context_->proven_prepass_galois_images
            : nullptr;
    // A factor-base restart (rebuild_relation_factor_base_and_replay)
    // swaps in the rebuilt context's private storage, so the storage and
    // the finish workspace are read again after every restart.
    detail::ClassGroupContextStorage* execution_storage =
            private_storage_.get();
    const bool native_hnf_finish =
            class_unit_transaction_context_ != nullptr &&
            class_unit_transaction_context_->audit.policy.selected &&
            class_unit_transaction_context_->audit.policy.units ==
                    detail::NativeUnitStrategy::hnf;
    detail::HnfFinishWorkspace* finish_workspace =
            native_hnf_finish
                    ? &execution_storage->hnf_finish_workspace
                    : nullptr;
    if (finish_workspace != nullptr) {
        finish_workspace->clear();
    }
    execution_storage->finish_state.reset();
    {
        SILEX_PROFILE_SCOPE(active_diagnostics,
                            DiagnosticsModule::class_group,
                            "class_group.contract_scheduler_prepass");
        slong relation_kernel_units_target = 0;
        const FactorBase* base = factor_base();
        if (base != nullptr && base->is_defined() &&
            relation_kernel_unit_target(
                    relation_kernel_units_target, order, options) &&
            relation_kernel_units_target <=
                    WORD_MAX - kRelationSurplus) {
            relation_kernel_units_target_ =
                    relation_kernel_units_target;
            configure_partial_relations_(options);

            detail::SubfactorBaseSchedule subfactor_base_schedule;
            detail::RelationAdmissionCache cache;
            NormPrefilter norm_prefilter;
            const slong add_need =
                    kRelationSurplus +
                    relation_kernel_units_target;
            flint::Fmpz active_factor_base_bound;
            flint::fmpz_set(flint::FmpzRef(active_factor_base_bound),
                            factor_base_bound);
            bool prepass_ready = false;
            {
                SILEX_PROFILE_SCOPE(
                        active_diagnostics, DiagnosticsModule::class_group,
                        "class_group.contract_prepass_subfactor_base");
                prepass_ready = build_initial_subfactor_base(
                        subfactor_base_schedule, *base,
                        flint::FmpzConstRef(active_factor_base_bound));
            }
            // The admission cache has its own scope inside.
            prepass_ready =
                    prepass_ready &&
                    detail::initialize_relation_admission_cache(
                            *this, cache, order, add_need);
            if (prepass_ready &&
                subfactor_base_schedule.subfactor_base.empty()) {
                // An empty sub-factor base (every prime ideal in the base is
                // the last one above a rational prime whose primes are all
                // in the base) is not a failure: reference buch2.c (2.17.3),
                // Buchall_param goes back to START ("if (lg(F.subFB) == 1)
                // goto START", line 3858), which raises LIMC by
                // bnf_increase_LIMC (buch1.c) up to LIMCMAX = 4 log^2 |D|
                // with no LIMCMAX / 2 test, as the quadratic relation search
                // does.  Without a larger bound, the prepass fails as before.
                flint::Fmpz restart_max_bound;
                prepass_ready = relation_factor_base_restart_limit(
                        restart_max_bound, order);
                while (prepass_ready &&
                       subfactor_base_schedule.subfactor_base.empty()) {
                    SILEX_LOG(active_diagnostics,
                              DiagnosticsModule::class_group,
                              LogLevel::detail,
                              "empty prepass sub-factor base; enlarging the "
                              "factor base");
                    flint::Fmpz next_bound;
                    prepass_ready =
                            next_relation_factor_base_bound_to_limit(
                                    next_bound,
                                    flint::FmpzConstRef(
                                            active_factor_base_bound),
                                    flint::FmpzConstRef(
                                            restart_max_bound)) &&
                            detail::rebuild_relation_factor_base_and_replay(
                                    *this, cache, order,
                                    flint::FmpzConstRef(next_bound),
                                    add_need);
                    if (!prepass_ready || private_storage_ == nullptr) {
                        prepass_ready = false;
                        break;
                    }
                    execution_storage = private_storage_.get();
                    finish_workspace =
                            native_hnf_finish
                                    ? &execution_storage->hnf_finish_workspace
                                    : nullptr;
                    if (finish_workspace != nullptr) {
                        finish_workspace->clear();
                    }
                    execution_storage->finish_state.reset();
                    flint::fmpz_set(
                            flint::FmpzRef(active_factor_base_bound),
                            flint::FmpzConstRef(next_bound));
                    configure_partial_relations_(options);
                    base = factor_base();
                    prepass_ready = base != nullptr && base->is_defined() &&
                            build_initial_subfactor_base(
                                    subfactor_base_schedule, *base,
                                    flint::FmpzConstRef(
                                            active_factor_base_bound));
                }
            }
            if (prepass_ready) {
                SILEX_PROFILE_SCOPE(
                        active_diagnostics, DiagnosticsModule::class_group,
                        "class_group.contract_prepass_norm_prefilter");
                prepass_ready = build_norm_prefilter(
                        norm_prefilter, *base,
                        flint::FmpzConstRef(active_factor_base_bound), false,
                        &execution_storage->split_prime_search_memo);
            }
            if (prepass_ready) {
                RelationSearchControlState route_state;
                route_state.accepted_relations = relation_count();
                route_state.fail_limit = base->length() + 1;
                std::vector<slong> small_multiplier(
                        static_cast<std::size_t>(base->length()), 0);
                auto store_live_state = [&]() noexcept {
                    SILEX_PROFILE_SCOPE(
                            active_diagnostics,
                            DiagnosticsModule::class_group,
                            "class_group.contract_prepass_store_live_state");
                    // The stored state is read only for its torsion data,
                    // so the kept analytic finish embeddings and their log
                    // cache are released rather than stored.
                    route_state.analytic_finish_embeddings.clear();
                    route_state.analytic_finish_embedding_precision = 0;
                    detail::RelationFinishState next_state;
                    next_state.cache = cache;
                    next_state.subfactor_base_schedule =
                            subfactor_base_schedule;
                    next_state.route_state = std::move(route_state);
                    next_state.small_multiplier = small_multiplier;
                    flint::fmpz_set(
                            flint::FmpzRef(next_state.factor_base_bound),
                            flint::FmpzConstRef(active_factor_base_bound));
                    next_state.target_relation_kernel_units =
                            relation_kernel_units_target;
                    execution_storage->finish_state.emplace(
                            std::move(next_state));
                };

                // Every collection step below stops on the candidate and
                // relation caps, which also bound its relation target, so a
                // cap reached when the prepass ends limited it.  The run's
                // transaction keeps the cap for a proven computation that
                // gives up later.
                auto note_budget_cap = [&]() noexcept {
                    detail::note_relation_search_budget_cap(
                            class_unit_transaction_context_,
                            detail::relation_search_budget_cap_reached(
                                    route_state.candidates_tried,
                                    options.max_candidates,
                                    route_state.accepted_relations,
                                    options.max_relations));
                };
                bool goal_reached = false;
                auto compute_need =
                        [&](RelationNeedDecision& decision) noexcept {
                    SILEX_PROFILE_SCOPE(
                            active_diagnostics,
                            DiagnosticsModule::class_group,
                            "class_group.contract_prepass_compute_need");
                    return compute_relation_need(
                            decision, *this, *base,
                            relation_kernel_units_target);
                };
                auto update_need =
                        [&](RelationNeedDecision& decision) noexcept {
                    const slong outstanding = max_slong_value(
                            0, cache.target_relation_count -
                                       relation_count());
                    const slong next_need =
                            decision.need < outstanding
                                    ? outstanding
                                    : decision.need;
                    goal_reached = decision.goal_reached && next_need <= 0;
                    update_relation_need(route_state.completion, next_need);
                };

                RelationNeedDecision need_decision;
                bool prepass_ok = compute_need(need_decision);
                if (prepass_ok) {
                    update_need(need_decision);
                }
                // Reference buch2.c (2.17.3), Buchall_param: the inner
                // `do { ... } while (need)` loop runs small_norm while
                // `done_small <= KC + 1 || A`, `small_fail <= fail_limit`
                // and the relation-count heuristic allow it, and rnd_rel
                // otherwise, recomputing need from the reduced relation
                // matrix after each pass until it is zero.  Before the first
                // class-group/regulator check, A and R are still unset, so
                // there is no full-rank "lie", the small multiplier filter
                // applies (`j && !A`), and a pass that adds relations resets
                // small_fail.  The finish loop below is the same loop
                // re-entered after a check.
                while (prepass_ok && !goal_reached &&
                       route_state.completion.need > 0 &&
                       route_state.candidates_tried < options.max_candidates &&
                       route_state.accepted_relations < options.max_relations) {
                    cache.target_relation_count =
                            relation_collection_target_count(
                                    *this, options, route_state.completion);
                    const slong small_norm_relation_cap =
                            cache.relation_count_before_init +
                            2 * base->length() +
                            2 * (relation_kernel_units_target + 1) +
                            kRelationSurplus;
                    const slong relations_before = relation_count();
                    if (options.ideal_search_radius > 0 &&
                        order.degree() > 2 &&
                        route_state.done_small <= base->length() + 1 &&
                        route_state.small_fail <= route_state.fail_limit &&
                        relation_count() < small_norm_relation_cap) {
                        const slong small_norm_multiplier_index =
                                route_state.done_small %
                                (base->length() + 1);
                        SILEX_PROFILE_SCOPE(
                                active_diagnostics,
                                DiagnosticsModule::class_group,
                                "class_group.contract_small_norm_prepass");
                        prepass_ok = collect_small_norm_relations(
                                *this, order, &norm_prefilter,
                                cache.target_relation_count,
                                relation_kernel_units_target, options,
                                cache, subfactor_base_schedule, route_state,
                                small_norm_multiplier_index, true,
                                small_multiplier, true);
                        // Source relation completion (Buchall_param) sets
                        // `cache.end = cache.last` after every small_norm
                        // pass: the initial relation surplus only sizes the
                        // first request, and the next need is recomputed
                        // from the current rank and unit deficits.  Drop
                        // the stale target so update_need does not keep
                        // demanding the surplus.
                        cache.target_relation_count = relation_count();
                        if (relation_count() != relations_before) {
                            route_state.small_fail = 0;
                        } else {
                            ++route_state.small_fail;
                        }
                        ++route_state.done_small;
                    } else {
                        SILEX_PROFILE_SCOPE(
                                active_diagnostics,
                                DiagnosticsModule::class_group,
                                "class_group.contract_random_relations_prepass");
                        const slong dependent_trials_before =
                                route_state.completion.dependent_trials;
                        const slong subfactor_base_trials_before =
                                route_state.completion.subfactor_base_trials;
                        prepass_ok = collect_random_relations(
                                *this, order, &norm_prefilter,
                                cache.target_relation_count,
                                relation_kernel_units_target, options, cache,
                                subfactor_base_schedule, route_state, false,
                                false, active_diagnostics);
                        // A random pass that reaches the sub-factor-base
                        // schedule (the nreldep rotation and growth before
                        // rnd_rel, buch2.c lines 3950-3961) advances
                        // dependent_trials, or subfactor_base_trials when
                        // it grows the sub-factor base, and the next pass
                        // uses a new seed, so it is repeated even when the
                        // norm prefilter rejected all of its candidates.
                        // A pass that returns before the schedule (no
                        // useful pivot, or no relation room) changes
                        // nothing, so repeating it would not end; the
                        // prepass then stops as before.
                        if (prepass_ok &&
                            relation_count() == relations_before &&
                            route_state.completion.dependent_trials ==
                                    dependent_trials_before &&
                            route_state.completion.subfactor_base_trials ==
                                    subfactor_base_trials_before) {
                            break;
                        }
                    }
                    if (!prepass_ok || !compute_need(need_decision)) {
                        break;
                    }
                    update_need(need_decision);
                }
                slong unit_target_rank = -1;
                // Source relation-completion setup computes `invhr` before the
                // relation loop and then lets `reconstruct_regulator` validate the live
                // class/unit finish.  Run that existing finish check here so
                // an accepted `compute_inverse_residue` product is part of the reference
                // finish state before HNF
                // unit publication.  Class-group-only callers keep the old
                // fast prepass exit unless they explicitly request relation
                // kernel unit witnesses.
                const bool strict_finish_guard =
                        class_unit_transaction_context_ != nullptr &&
                        class_unit_transaction_context_
                                ->defer_relation_saturation_until_units;
                const bool opportunistic_finish_guard =
                        !strict_finish_guard &&
                        options.target_relation_kernel_units > 0;
                const bool run_finish_guard =
                        (strict_finish_guard ||
                         opportunistic_finish_guard) &&
                        order.parent() != nullptr &&
                        unit_rank(unit_target_rank, *order.parent()) &&
                        unit_target_rank > 0;
                // Analytic finish checks that failed and reached a
                // refinement, and the batch of the last random-relation
                // refinement that grew (detail::next_finish_refinement_batch).
                slong finish_stall_checks = 0;
                slong finish_refinement_batch = 1;
                while (prepass_ok && goal_reached &&
                       run_finish_guard) {
                    const bool goal_reached_before_finish = goal_reached;
                    AnalyticFinishDecision finish_decision =
                            apply_analytic_finish_check(
                                    *this, route_state, goal_reached, order,
                                    options, false, false, finish_workspace,
                                    active_diagnostics);
                    bool honesty_attempted = false;
                    if (finish_decision == AnalyticFinishDecision::finished) {
                        // The reference finish orders the compact-factor-base
                        // honesty proof after regulator reconstruction and
                        // before fundamental-unit extraction.  Share the
                        // ordinary relation route's proof checkpoint here so
                        // the prepass cannot publish an analytically finished
                        // class/unit state with unverified factor-base
                        // generation.
                        honesty_attempted = true;
                        finish_decision = apply_honesty_check(
                                *this, route_state, goal_reached, order,
                                &subfactor_base_schedule,
                                flint::FmpzConstRef(active_factor_base_bound),
                                false, active_diagnostics);
                    }
                    if (finish_decision == AnalyticFinishDecision::finished) {
                        execution_storage->analytic_finish_precision =
                                route_state.analytic_finish_precision;
                        if (route_state.analytic_finish_product_valid &&
                            route_state.analytic_finish_product_precision >
                                    0) {
                            flint::arb_set(
                                    flint::ArbRef(
                                            execution_storage
                                                    ->analytic_finish_product),
                                    flint::ArbConstRef(
                                            route_state
                                                    .analytic_finish_product));
                            execution_storage
                                    ->analytic_finish_product_precision =
                                    route_state
                                            .analytic_finish_product_precision;
                            execution_storage
                                    ->analytic_finish_product_valid = true;
                        } else {
                            flint::arb_zero(
                                    flint::ArbRef(
                                            execution_storage
                                                    ->analytic_finish_product));
                            execution_storage
                                    ->analytic_finish_product_precision = 0;
                            execution_storage
                                    ->analytic_finish_product_valid = false;
                        }
                        note_budget_cap();
                        store_live_state();
                        return true;
                    }
                    if (honesty_attempted) {
                        // Once the analytic finish reaches the honesty
                        // checkpoint, failure to establish the proof is a
                        // terminal prepass outcome.  In particular, do not
                        // reinterpret it as the opportunistic analytic
                        // fallback below and publish the unchecked state.
                        prepass_ok = false;
                        break;
                    }
                    if (opportunistic_finish_guard) {
                        // The non-deferred prepass is allowed to seed HNF
                        // unit publication with a reference compute_inverse_residue product
                        // only after reconstruct_regulator accepts it.  If reconstruct_regulator asks
                        // for more work, keep the previous prepass result and
                        // leave the product unpublished; the strict deferred
                        // path below still follows the source retry loop.
                        goal_reached = goal_reached_before_finish;
                        flint::arb_zero(
                                flint::ArbRef(
                                        execution_storage
                                                ->analytic_finish_product));
                        execution_storage
                                ->analytic_finish_product_precision = 0;
                        execution_storage
                                ->analytic_finish_product_valid = false;
                        SILEX_PROFILE_EVENT(
                                active_diagnostics,
                                DiagnosticsModule::class_group,
                                "class_group.contract_finish_deferred");
                        break;
                    }
                    if (finish_decision == AnalyticFinishDecision::failed ||
                        finish_decision ==
                                AnalyticFinishDecision::restart_factor_base) {
                        prepass_ok = false;
                        break;
                    }
                    if (route_state.completion.need <= 0 ||
                        route_state.candidates_tried >=
                                options.max_candidates ||
                        route_state.accepted_relations >=
                                options.max_relations) {
                        break;
                    }

                    cache.target_relation_count =
                            relation_collection_target_count(
                                    *this, options, route_state.completion);
                    if (finish_stall_checks < WORD_MAX) {
                        ++finish_stall_checks;
                    }
                    // Crossover to the Galois-orbit prepass: from the
                    // kProvenGaloisImageStallStart-th failed check on, a
                    // proven degree-4 Galois order searches one prime per
                    // Galois orbit and adds the Galois images of the
                    // relations it stores (see proven_galois_images above).
                    // An order whose automorphisms are not all found keeps
                    // the plain prepass.
                    if (proven_galois_images != nullptr &&
                        subfactor_base_schedule.galois_orbit_labels.empty() &&
                        finish_stall_checks >=
                                detail::kProvenGaloisImageStallStart &&
                        !detail::ComputeTestSeams::
                                proven_galois_crossover_disabled()) {
                        prepass_ok = activate_proven_galois_images(
                                *this, subfactor_base_schedule, *base, order,
                                *proven_galois_images, active_diagnostics);
                        if (!prepass_ok) {
                            break;
                        }
                        // Silex choice, not a reference rule: the
                        // small_norm schedule (done_small, small_fail)
                        // starts again over the trimmed ideal list, so
                        // that each orbit representative is searched with
                        // the Galois images and the content removal of
                        // relation_search.cpp.  The reference never
                        // resets these
                        // counters.  small_multiplier is kept, so
                        // filter_small_norm_multiplier_useful keeps its
                        // earlier values.  The relations found so far are
                        // kept.
                        if (!subfactor_base_schedule.galois_orbit_labels
                                     .empty()) {
                            route_state.done_small = 0;
                            route_state.small_fail = 0;
                        }
                    }
                    // From the detail::kFinishRefinementStallStart-th failed
                    // check on, a random-relation refinement asks for a
                    // growing batch on top of the scheduler's target.
                    const bool finish_refinement_grows =
                            finish_stall_checks >=
                                    detail::kFinishRefinementStallStart &&
                            !detail::ComputeTestSeams::
                                    finish_refinement_growth_disabled();
                    bool small_norm_refinement_attempted = false;
                    const slong small_norm_relation_cap =
                            cache.relation_count_before_init +
                            2 * base->length() +
                            2 * (relation_kernel_units_target + 1) +
                            kRelationSurplus;
                    // Source relation-completion setup handles regulator reconstruction
                    // relation-defect requests by re-entering the
                    // small_norm branch first, with the full-rank "lie" and
                    // squash-index rotation active, before falling through to
                    // random_relation_search.  Native FLINT-backed small_norm contract input
                    // is available here, so mirror that high-level scheduling
                    // rather than adding random rows directly.
                    if (options.ideal_search_radius > 0 &&
                        order.degree() > 2 &&
                        (route_state.done_small <= base->length() + 1 ||
                         has_presentation()) &&
                        route_state.small_fail <= route_state.fail_limit &&
                        relation_count() < small_norm_relation_cap) {
                        small_norm_refinement_attempted = true;
                        const slong before = relation_count();
                        const slong small_norm_multiplier_index =
                                route_state.done_small %
                                (base->length() + 1);
                        SILEX_PROFILE_SCOPE(
                                active_diagnostics,
                                DiagnosticsModule::class_group,
                                "class_group.contract_analytic_small_norm");
                        prepass_ok = collect_small_norm_relations(
                                *this, order, &norm_prefilter,
                                cache.target_relation_count,
                                relation_kernel_units_target, options,
                                cache, subfactor_base_schedule, route_state,
                                small_norm_multiplier_index, false,
                                small_multiplier, true);
                        // As in the first pass: drop the outstanding
                        // surplus after small_norm (`cache.end = cache.last`).
                        cache.target_relation_count = relation_count();
                        if (relation_count() != before) {
                            route_state.small_fail = 0;
                        } else {
                            ++route_state.small_fail;
                        }
                        ++route_state.done_small;
                    }
                    if (!small_norm_refinement_attempted) {
                        const slong scheduler_target =
                                cache.target_relation_count;
                        if (finish_refinement_grows) {
                            finish_refinement_batch =
                                    detail::next_finish_refinement_batch(
                                            finish_refinement_batch);
                            cache.target_relation_count =
                                    detail::stalled_finish_refinement_target(
                                            cache.target_relation_count,
                                            relation_count(),
                                            options.max_relations,
                                            finish_refinement_batch);
                            SILEX_PROFILE_EVENT(
                                    active_diagnostics,
                                    DiagnosticsModule::class_group,
                                    "class_group.contract_finish_batch_grown");
                        }
                        SILEX_PROFILE_SCOPE(
                                active_diagnostics,
                                DiagnosticsModule::class_group,
                                "class_group.contract_analytic_refinement");
                        auto random_sweep = [&]() noexcept {
                            return collect_random_relations(
                                    *this, order, &norm_prefilter,
                                    cache.target_relation_count,
                                    relation_kernel_units_target, options,
                                    cache, subfactor_base_schedule,
                                    route_state, false, false,
                                    active_diagnostics);
                        };
                        slong sweep_before = relation_count();
                        if (!(finish_refinement_grows &&
                              detail::ComputeTestSeams::
                                      take_finish_refinement_empty_pass())) {
                            prepass_ok = random_sweep();
                        }
                        // One random sweep adds at most one relation per
                        // useful pivot, which can be fewer than a grown
                        // batch.  Repeat the sweep with need recomputed
                        // after each, until the batch is reached, the
                        // candidate or relation cap is hit, or a sweep adds
                        // nothing; the next finish check then sees the whole
                        // batch.  Each repeat adds a relation, so the repeats
                        // end.  Repeating to fill a batch is Silex's own
                        // rule: the reference Buchall_param runs one
                        // rnd_rel per refinement once the rank is full.  Only
                        // the nreldep schedule advancing on each sweep
                        // follows the reference.
                        while (finish_refinement_grows && prepass_ok &&
                               relation_count() > sweep_before &&
                               relation_count() <
                                       cache.target_relation_count &&
                               route_state.candidates_tried <
                                       options.max_candidates &&
                               route_state.accepted_relations <
                                       options.max_relations) {
                            if (compute_need(need_decision)) {
                                update_need(need_decision);
                            }
                            detail::ComputeTestSeams::
                                    count_finish_refinement_repeat_sweep();
                            sweep_before = relation_count();
                            prepass_ok = random_sweep();
                        }
                        // Drop only the grown surplus the refinement did not
                        // reach, so the next check is asked for when the
                        // scheduler's own request is met, as after a
                        // reference refinement.  A scheduler request left
                        // unmet stays, so a refinement that adds nothing
                        // ends the prepass as the reference request does.
                        if (finish_refinement_grows &&
                            relation_count() < cache.target_relation_count) {
                            cache.target_relation_count = max_slong_value(
                                    relation_count(), scheduler_target);
                        }
                    }
                    if (prepass_ok && compute_need(need_decision)) {
                        update_need(need_decision);
                    }
                }
                if (prepass_ok && goal_reached &&
                    (!run_finish_guard ||
                     opportunistic_finish_guard)) {
                    note_budget_cap();
                    store_live_state();
                    return true;
                }
                if (prepass_ok) {
                    note_budget_cap();
                }
            }
        }
    }
    return false;
}

bool ClassGroupContext::extend_relation_kernel_units_(
        const Order& order,
        flint::FmpzConstRef factor_base_bound,
        const detail::ClassGroupRelationOptions& options) noexcept {
    const DiagnosticsContext* active_diagnostics =
            options.diagnostics != nullptr ? options.diagnostics : diagnostics_;
    SILEX_PROFILE_SCOPE(active_diagnostics, DiagnosticsModule::class_group,
                        "class_group.extend_relation_kernel_units");
    // Each attempt starts clean, even one its guards reject below.
    detail::ClassGroupRelationSearchAccess::clear_factor_base_honesty_failure(
            *this);
    if (!detail::order_has_parented_basis(order) || !order.is_maximal() ||
        !same_order_parent(parent(), &order) || !has_factor_base() ||
        options.coordinate_search_radius < 1 ||
        options.ideal_search_radius < 0 ||
        options.target_relation_kernel_units < 0 ||
        options.post_finite_refinement_phase_budget < 0 ||
        options.max_candidates < 0 || options.max_relations < 0 ||
        (options.relation_saturation_aux_prime_bound != 0 &&
         options.relation_saturation_aux_prime_bound < 2) ||
        options.relation_saturation_max_appends_per_ell < 0 ||
        !detail::valid_certification_request(options.requested_certification)) {
        return false;
    }

    return run_native_experimental_relation_route_(
            order, factor_base_bound, options,
            false);
}

bool ClassGroupContext::compute_relation_candidate_(
        const Order& order,
        flint::FmpzConstRef factor_base_bound,
        const detail::ClassGroupRelationOptions& options) noexcept {
    const DiagnosticsContext* active_diagnostics =
            options.diagnostics != nullptr ? options.diagnostics : diagnostics_;
    SILEX_PROFILE_SCOPE(active_diagnostics, DiagnosticsModule::class_group,
                        "class_group.compute_candidate");
    SILEX_VERBOSE(active_diagnostics, DiagnosticsModule::class_group,
                  VerboseLevel::progress,
                  "class-group candidate computation started");
    // Each attempt starts clean, even one its guards reject below.
    detail::ClassGroupRelationSearchAccess::clear_factor_base_honesty_failure(
            *this);
    if (!detail::order_has_parented_basis(order) || !order.is_maximal() ||
        options.coordinate_search_radius < 1 ||
        options.ideal_search_radius < 0 ||
        options.target_relation_kernel_units < 0 ||
        options.post_finite_refinement_phase_budget < 0 ||
        options.max_candidates < 0 || options.max_relations < 0 ||
        (options.relation_saturation_aux_prime_bound != 0 &&
         options.relation_saturation_aux_prime_bound < 2) ||
        options.relation_saturation_max_appends_per_ell < 0 ||
        !detail::valid_certification_request(options.requested_certification)) {
        return false;
    }

    SILEX_PROFILE_EVENT(active_diagnostics, DiagnosticsModule::class_group,
                        "class_group.build_factor_base");
    const bool paired_transaction =
            class_unit_transaction_context_ != nullptr;
    const detail::ClassUnitExecutionPolicy* const policy =
            paired_transaction
            ? &class_unit_transaction_context_->audit.policy
            : nullptr;
    const bool native_complete_factor_base =
            policy != nullptr &&
            policy->factor_base ==
                    detail::NativeFactorBaseStrategy::complete;
    const bool native_complete_factor_base_strategy_valid =
            native_complete_factor_base &&
            policy->relations ==
                    detail::NativeRelationStrategy::native_experimental;
    const bool native_relation_completion_strategy_valid =
            policy != nullptr &&
            policy->factor_base ==
                    detail::NativeFactorBaseStrategy::
                            relation_completion &&
            ((order.degree() == 2 &&
              policy->relations ==
                      detail::NativeRelationStrategy::
                              relation_completion_table) ||
             (order.degree() >= 3 && policy->relations ==
                      detail::NativeRelationStrategy::
                              relation_completion_prepass));
    if (paired_transaction &&
        (!class_unit_transaction_context_->audit.policy.selected ||
         (class_unit_transaction_context_->audit.policy.factor_base !=
                  detail::NativeFactorBaseStrategy::complete &&
          class_unit_transaction_context_->audit.policy.factor_base !=
                  detail::NativeFactorBaseStrategy::relation_completion) ||
         ((native_complete_factor_base &&
           !native_complete_factor_base_strategy_valid) ||
          (class_unit_transaction_context_->audit.policy.factor_base ==
                   detail::NativeFactorBaseStrategy::relation_completion &&
           !native_relation_completion_strategy_valid)))) {
        return false;
    }
    flint::Fmpz route_factor_base_bound;
    flint::fmpz_set(flint::FmpzRef(route_factor_base_bound),
                    factor_base_bound);
    bool retry_native_requested_bound = false;
    {
        SILEX_PROFILE_SCOPE(active_diagnostics,
                            DiagnosticsModule::class_group,
                            "class_group.route_bound_select");
        constexpr ulong kNativeRelationCompletionStartMinPublicBound = 512;
        if (!paired_transaction &&
            order.degree() >= 5 &&
            flint::fmpz_cmp_ui(factor_base_bound,
                               kNativeRelationCompletionStartMinPublicBound) > 0) {
            detail::RelationFactorBasePlan plan;
            if (build_relation_factor_base_plan(
                        plan, order, active_diagnostics) &&
                flint::fmpz_cmp(
                        flint::FmpzConstRef(plan.working_bound),
                        factor_base_bound) < 0) {
                flint::fmpz_set(flint::FmpzRef(route_factor_base_bound),
                                flint::FmpzConstRef(plan.working_bound));
                retry_native_requested_bound = true;
            }
        }
        if (!flint::fmpz_equal(flint::FmpzConstRef(route_factor_base_bound),
                               factor_base_bound)) {
            SILEX_LOG(active_diagnostics, DiagnosticsModule::class_group,
                      LogLevel::detail,
                      "relation completion initial relation factor-base bound "
                      "selected");
        }
    }

    const auto try_route_bound = [&](flint::FmpzConstRef bound) noexcept {
        SILEX_PROFILE_SCOPE(active_diagnostics, DiagnosticsModule::class_group,
                            "class_group.route_bound_attempt");
        ClassGroupContext candidate(order);
        candidate.class_unit_transaction_context_ = class_unit_transaction_context_;
        candidate.set_diagnostics(active_diagnostics);
        bool factor_base_ok = false;
        {
            SILEX_PROFILE_SCOPE(active_diagnostics,
                                DiagnosticsModule::class_group,
                                "class_group.route_bound_factor_base");
            if (candidate.is_defined()) {
                if (paired_transaction &&
                        class_unit_transaction_context_->audit.policy
                                        .factor_base ==
                                detail::NativeFactorBaseStrategy::
                                        relation_completion) {
                    factor_base_ok =
                            candidate.build_relation_factor_base_(bound);
                } else {
                    factor_base_ok = candidate.build_factor_base(bound);
                }
            }
        }
        if (!factor_base_ok) {
            return false;
        }
        bool search_ok = false;
        {
            SILEX_PROFILE_SCOPE(active_diagnostics,
                                DiagnosticsModule::class_group,
                                "class_group.route_bound_search");
            search_ok = candidate.run_native_experimental_relation_route_(
                    order, bound, options, true);
        }
        if (!search_ok ||
            (options.requested_certification == CertificationMode::unknown &&
             candidate.certification_status() != CertificationMode::unknown)) {
            SILEX_LOG(active_diagnostics, DiagnosticsModule::class_group,
                      LogLevel::detail,
                      "class-group candidate computation did not reach goal");
            return false;
        }

        {
            SILEX_PROFILE_SCOPE(active_diagnostics,
                                DiagnosticsModule::class_group,
                                "class_group.route_bound_commit");
            swap(candidate);
            set_diagnostics(active_diagnostics);
        }
        return true;
    };

    bool route_ok =
            try_route_bound(flint::FmpzConstRef(route_factor_base_bound));
    if (!route_ok && retry_native_requested_bound) {
        SILEX_LOG(active_diagnostics, DiagnosticsModule::class_group,
                  LogLevel::detail,
                  "native relation route retrying requested factor-base bound");
        route_ok = try_route_bound(factor_base_bound);
    }
    if (!route_ok) {
        return false;
    }
    SILEX_DEBUG_CHECK(
            active_diagnostics, DiagnosticsModule::class_group,
            DebugLevel::cheap, "class-group relation source count",
            relations_.length() == static_cast<slong>(relation_sources_.size()));
    SILEX_VERBOSE(active_diagnostics, DiagnosticsModule::class_group,
                  VerboseLevel::progress,
                  "class-group candidate computation finished");
    return true;
}

bool ClassGroupContext::compute_candidate(
        const Order& order,
        flint::FmpzConstRef factor_base_bound,
        const ClassGroupCandidateOptions& options) noexcept {
    detail::ClassGroupRelationOptions policy;
    return class_unit_transaction_context_ == nullptr &&
           standalone_candidate_policy(policy, order, options) &&
           compute_relation_candidate_(order, factor_base_bound, policy);
}

}  // namespace silex
