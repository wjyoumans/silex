#pragma once

#include <array>
#include <memory>
#include <atomic>
#include <vector>

#include <silex/class_group.hpp>
#include <silex/flint/arb_mat.hpp>
#include <silex/flint/fmpq.hpp>
#include <silex/flint/fmpz_mat.hpp>
#include <silex/order_unit.hpp>

namespace silex {

class ResidueField;
class ResidueFieldElement;
class ResidueFieldQuotientLog;
class Signature;

namespace detail {

struct CompactFieldModulusCache;
struct FactoredLogMemo;
struct HnfFinishWorkspace;
struct HnfUnitPivotProbe;
struct CompactRelationUnitGroupStorage;

class CompactRelationUnitGroup {
public:
    CompactRelationUnitGroup() noexcept;
    ~CompactRelationUnitGroup() noexcept;

    CompactRelationUnitGroup(const CompactRelationUnitGroup&) = delete;
    CompactRelationUnitGroup& operator=(
            const CompactRelationUnitGroup&) = delete;

    CompactRelationUnitGroup(CompactRelationUnitGroup&& other) noexcept;
    CompactRelationUnitGroup& operator=(
            CompactRelationUnitGroup&& other) noexcept;

    void swap(CompactRelationUnitGroup& other) noexcept;
    void clear() noexcept;
    bool is_set() const noexcept;
    slong free_rank() const noexcept;
    slong relation_generator_count() const noexcept;
    slong exponents_exceeding_slong() const noexcept;
    slong maximum_exponent_bits() const noexcept;
    bool exact_kernel_verified() const noexcept;
    bool regulator(flint::ArbRef out) const noexcept;
    bool class_regulator_index_bound(
            flint::FmpzRef out,
            const ClassGroupContext& class_group,
            flint::ArbConstRef analytic_class_regulator_product,
            slong precision) const noexcept;

private:
    friend bool set_hnf_compact_relation_units(
            CompactRelationUnitGroup& out,
            const Order& order,
            const ClassGroupContext& class_group,
            EmbeddingContext& embeddings,
            flint::ArbConstRef analytic_hR,
            HnfFinishWorkspace* workspace,
            slong precision) noexcept;

    std::unique_ptr<CompactRelationUnitGroupStorage> storage_;
};

enum class OrdinaryUnitCoordinateOutcome {
    unknown,
    not_unit,
    verified,
};

enum class OrdinaryUnitCoordinateStage {
    none,
    input_validation,
    exact_unit_test,
    precision_exhausted,
    exact_verification,
};

struct OrdinaryUnitCoordinates {
    flint::Fmpz torsion_exponent;
    flint::FmpzMat free_exponents{1, 0};
    slong work_precision = 0;
    bool defined = false;
};

struct OrdinaryUnitCoordinateResult {
    bool success = false;
    OrdinaryUnitCoordinateOutcome outcome =
            OrdinaryUnitCoordinateOutcome::unknown;
    OrdinaryUnitCoordinateStage stage = OrdinaryUnitCoordinateStage::none;
    slong work_precision = 0;
};

const char* ordinary_unit_coordinate_stage_name(
        OrdinaryUnitCoordinateStage stage) noexcept;
// Both overloads accept `proven` and `grh` unit groups.  `not_unit` comes
// only from the exact membership test, and a returned decomposition is
// exactly verified, so both hold for either label.  A unit outside the span
// of the group's units fails (unknown) and is not rejected.
bool ordinary_unit_coordinates(
        OrdinaryUnitCoordinateResult& result,
        OrdinaryUnitCoordinates& out,
        const OrderUnitGroup& group,
        const Element& value,
        EmbeddingContext& embeddings,
        slong start_precision,
        slong max_precision) noexcept;
bool ordinary_unit_coordinates(
        OrdinaryUnitCoordinateResult& result,
        OrdinaryUnitCoordinates& out,
        const OrderUnitGroup& group,
        const FactoredElement& value,
        EmbeddingContext& embeddings,
        slong start_precision,
        slong max_precision) noexcept;

// compact_independent's lower bound (1/r)^r ((21/128) log(n) / n^2)^(2r) on a
// nonzero Gram determinant, defined in order_unit.cpp.
bool compact_independence_lower_bound(flint::Arb& out,
                                      slong degree,
                                      slong rank,
                                      slong precision) noexcept;

bool compute_power(Element& out,
                   const Element& base,
                   slong exponent) noexcept;

// Torsion invariant.  Every unit group that the installed API can produce
// carries the torsion subgroup that Silex computes for its order
// (rank_zero_torsion): the public setters compute it, set() copies it, and
// the saturation routines keep it or recompute it when they adjoin a root.
// The only way to install other torsion is the cached-torsion hook below,
// and its internal callers pass torsion computed by rank_zero_torsion for
// the same order (the rank-one relation-kernel scan), the roots of unity of
// the field whose generator lies in the order, which is then the torsion of
// the order (HNF unit publication), or the torsion already stored in the
// group whose basis they change, which by this invariant is the computed
// torsion (adjoin_verified_dependent_relation and
// reduce_stored_relation_units).  A cached pair is checked to
// be a cyclic group of roots of unity in the order, not to be all of them,
// so under-claimed torsion (for example -1 on Z[i]) is accepted there.
//
// The unit proofs depend on the torsion: at a prime ell dividing w the
// saturation kernels carry a torsion column, so wrong torsion can hide an
// ell-th root.  Therefore the public routines that label a unit group
// proven, OrderUnitGroup::prove_index_bound, saturate_index_bounded and
// saturate_index_bounded_adaptive, and prove_local_saturated, which records
// verified ell-local proofs, check order_unit_torsion_is_computed on their
// input after their argument checks and before any work, and fail closed
// (return false, output unchanged) otherwise.
// ClassGroupContext::try_certify_with_units treats a proven unit group
// without computed torsion as unproven, and the grh labels of a class/unit
// pair are published only through
// ClassGroupCertificationAccess::publish_grh_labels, which checks the
// torsion too.  Internal paths that build the group themselves rely on the
// invariant instead of checking it again; they say so where they do.
//
// Noninstalled unit-installation hook.  `trusted` skips the per-generator
// unit check for internal routes whose generators are already known units.
// Cached torsion (both pointers or neither) replaces the torsion
// recomputation; it is accepted only when cached_torsion_is_valid holds.
// The installed group always publishes unknown certification; proven
// publication re-derives torsion (see order_unit_torsion_is_computed).
// A non-null `memo` is passed to the log embeddings of the independence
// and regulator checks; it never changes the installed group.
class OrderUnitGroupAccess {
public:
    static bool set_units(
            OrderUnitGroup& out,
            const Order& order,
            FactoredElementSpan generators,
            EmbeddingContext& embeddings,
            slong precision,
            bool trusted,
            const flint::Fmpz* cached_torsion_order,
            const OrderElement* cached_torsion_generator,
            FactoredLogMemo* memo = nullptr) noexcept;

    // set_units for a trusted unit-basis transform whose result needs
    // exponents wider than slong.  `rebuilt[i]` is the word-size unit equal
    // to row i of `wide` (rebuilt by the bounded compact reconstruction); it
    // becomes free generator i, and free_generator returns it.  `wide` is
    // kept as the stored wide form and is left empty on success.
    static bool set_units_with_wide_form(
            OrderUnitGroup& out,
            const Order& order,
            FactoredElementSpan rebuilt,
            WideFactoredUnits& wide,
            EmbeddingContext& embeddings,
            slong precision,
            FactoredLogMemo* memo = nullptr) noexcept;

    // The stored wide form of the free generators, or null when they are
    // stored with word-size exponents only.
    static const WideFactoredUnits* wide_free_generators(
            const OrderUnitGroup& group) noexcept {
        return group.is_set() ? group.wide_free_generators_.get() : nullptr;
    }

    // OrderUnitGroup::saturate_local_with_kernel_ for tests of the shared
    // field-modulus cache.
    static bool saturate_local_with_kernel(
            OrderUnitGroup& out,
            bool& changed,
            const OrderUnitGroup& group,
            flint::FmpzMatConstRef kernel,
            flint::FmpzConstRef ell,
            EmbeddingContext& embeddings,
            slong precision,
            CompactFieldModulusCache* field_modulus_cache) noexcept {
        return out.saturate_local_with_kernel_(changed, group, kernel, ell,
                                               embeddings, precision,
                                               field_modulus_cache);
    }

    // OrderUnitGroup::prove_local_saturated_ (standalone mode) and
    // prove_local_saturated_stable_in_place_ with a caller-supplied
    // `field_unit_rank`, as prove_index_bound passes it, for tests that the
    // supplied rank is still checked against the group's free rank.
    static bool prove_local_saturated_with_rank(
            OrderUnitGroup& out,
            ProofState& status,
            bool& changed,
            const OrderUnitGroup& group,
            flint::FmpzConstRef ell,
            slong aux_target_len,
            flint::FmpzConstRef aux_bound,
            EmbeddingContext& embeddings,
            slong precision,
            slong field_unit_rank) noexcept {
        return out.prove_local_saturated_(
                status, changed, group, ell, aux_target_len, aux_bound,
                embeddings, precision,
                OrderUnitGroup::LocalSaturationProofMode::standalone, nullptr,
                field_unit_rank);
    }
    // As in prove_index_bound, `owner` runs the proof and `group` receives
    // it in place.
    static bool prove_local_saturated_stable_in_place_with_rank(
            OrderUnitGroup& owner,
            ProofState& status,
            bool& changed,
            OrderUnitGroup& group,
            flint::FmpzConstRef ell,
            slong aux_target_len,
            flint::FmpzConstRef aux_bound,
            EmbeddingContext& embeddings,
            slong precision,
            slong field_unit_rank) noexcept {
        return owner.prove_local_saturated_stable_in_place_(
                status, changed, group, ell, aux_target_len, aux_bound,
                embeddings, precision, group.unit_proof_record_count_,
                nullptr, field_unit_rank);
    }

    // The bodies of OrderUnitGroup::saturate_index_bounded and
    // saturate_index_bounded_adaptive.  After the argument checks, and
    // before any work, `check_torsion` requires order_unit_torsion_is_computed
    // on `group` and otherwise fails closed (output unchanged); the public
    // methods pass true.  An internal caller may pass false only for a group
    // it built itself, relying on the invariant above.
    static bool saturate_index_bounded_body(
            OrderUnitGroup& out,
            bool& changed,
            bool& stable,
            const OrderUnitGroup& group,
            EmbeddingContext& embeddings,
            slong aux_target_len,
            flint::FmpzConstRef aux_bound,
            slong max_passes,
            slong precision,
            bool check_torsion) noexcept;
    static bool saturate_index_bounded_adaptive_body(
            OrderUnitGroup& out,
            bool& changed,
            bool& stable,
            const OrderUnitGroup& group,
            EmbeddingContext& embeddings,
            slong aux_target_len,
            flint::FmpzConstRef aux_bound_start,
            flint::FmpzConstRef aux_bound_max,
            slong max_passes,
            slong precision,
            bool check_torsion) noexcept;
};

inline bool order_unit_group_set_units_internal(
        OrderUnitGroup& out,
        const Order& order,
        FactoredElementSpan generators,
        EmbeddingContext& embeddings,
        slong precision,
        bool trusted,
        const flint::Fmpz* cached_torsion_order = nullptr,
        const OrderElement* cached_torsion_generator = nullptr,
        FactoredLogMemo* memo = nullptr) noexcept {
    return OrderUnitGroupAccess::set_units(
            out, order, generators, embeddings, precision, trusted,
            cached_torsion_order, cached_torsion_generator, memo);
}

// True when `generator` lies in `order` and has multiplicative order exactly
// `torsion_order` (a positive integer fitting in slong).
bool order_element_has_exact_order(const OrderElement& generator,
                                   const Order& order,
                                   flint::FmpzConstRef torsion_order) noexcept;

// True when (`torsion_order`, `torsion_generator`) can be torsion of
// `order`: `torsion_order` is a positive even integer w with phi(w) dividing
// [K : Q] (Q(zeta_w) is a subfield of K), and `torsion_generator` lies in
// `order` and has multiplicative order exactly w.  The degree test comes
// first, so an impossible w is rejected before any power is computed.  It
// does not show that the pair is all of the torsion; see
// order_unit_torsion_is_computed.
bool cached_torsion_is_valid(const Order& order,
                             flint::FmpzConstRef torsion_order,
                             const OrderElement& torsion_generator) noexcept;

// True when the torsion stored in `units` is the torsion subgroup of its
// order as Silex computes it (rank_zero_torsion): the stored order equals the
// computed order and the stored generator has exactly that order.  Proven
// unit publication calls this so that it never relies on torsion data that
// was supplied rather than computed.
bool order_unit_torsion_is_computed(const OrderUnitGroup& units) noexcept;

// A cost cut of the order_t2_unit_minimum_bound radius schedule, for
// prove_index_bound.  After a complete pass at radius R_k that finds no
// unit, B = R_k is already certified (REG-t2min-regulator-bound, Evaluation
// procedure, step 2, and Monotonicity), so the schedule may stop there.  It
// stops when the pass reached at least kT2MinimumCutWorkPerPrime times as
// many lattice points and enumeration steps as there are primes up to the
// index bound floor(R_G / bound(R_k)), and that index bound is at most
// `max_index_bound`: a later pass reaches at least as many, and it can only
// remove primes up to that index bound from the scan (for the exact values;
// the computed index bound is not claimed monotone in B, see Monotonicity,
// so the cut's may be below the full schedule's, and the scan then may be
// proven where the full evaluation would be unavailable, certified by the B
// of the cut).  The index bound is evaluated at the first pass that reaches
// kT2MinimumCutWorkPerPrime times `ceiling_primes`, and then at the first
// pass that reaches that multiple of its prime count, so typically at most
// two evaluations; the cut is given up when an evaluated index bound is
// above `max_index_bound`.  A cost choice only: any B the search returns is
// certified.
struct T2MinimumScheduleCut {
    // R_G of the index bound (borrowed, positive and finite).
    const arb_struct* subgroup_regulator = nullptr;
    // The number of primes up to the index bound at the largest radius
    // (order_t2_minimum_regulator_ceiling), at least one; no index bound
    // the schedule certifies is smaller.
    slong ceiling_primes = 1;
    // The cut needs an index bound at most this.
    slong max_index_bound = 0;
    // Set by order_t2_minimum_regulator_lower_bound.
    slong r1 = 0;
    slong r2 = 0;
    // Outputs: true when B is the radius of a pass before the end of the
    // schedule, and then `lower` is regulator_lower_bound_t2_minimum at
    // that B.
    bool cut = false;
    flint::Arb lower;
};

// REG-t2min-regulator-bound (silex-research, research/proofs/regulator),
// Evaluation procedure, step 2: a dyadic B with T2(e) >= B for every
// non-torsion unit e of `order`.  A certified Fincke-Pohst enumeration of
// the order lattice under T2 (Arb Gram of an LLL-reduced basis, pruning
// only branches whose partial sum is certainly >= the radius) runs at the
// radii n (11/10)^k up to 60 n; every point it reaches is shown in exact
// arithmetic to have |N| != 1 or alpha^w = 1, w = `torsion_order` (any
// positive exponent is sound), or else, being a unit not shown to be
// torsion, lowers the radius to the lower endpoint of its T2.  B is the
// radius of the first pass that finds such a unit or reaches 60 n, or of
// the last complete pass when a pass exceeds its work caps or a non-null
// `cut` (with r1 and r2 set) stops the schedule.  False when no pass
// completes or the input is invalid.  B > n is not checked here.
bool order_t2_unit_minimum_bound(flint::FmpqRef out,
                                 const Order& order,
                                 flint::FmpzConstRef torsion_order,
                                 slong precision,
                                 T2MinimumScheduleCut* cut = nullptr) noexcept;

// The lower endpoint of the REG-t2min-regulator-bound bound
// (l(n, B)^r 2^r2 / (n G_r))^(1/2) with B = order_t2_unit_minimum_bound
// (regulator_lower_bound_t2_minimum, steps 1 and 3 to 5).  False, `out`
// unchanged, when unit rank is zero or either step fails.  A non-null
// `cut` lets the schedule stop early (T2MinimumScheduleCut).
bool order_t2_minimum_regulator_lower_bound(
        flint::ArbRef out,
        const Order& order,
        flint::FmpzConstRef torsion_order,
        slong precision,
        T2MinimumScheduleCut* cut = nullptr) noexcept;

// regulator_lower_bound_t2_minimum at B = the last radius of the
// order_t2_unit_minimum_bound schedule (at least 60 n), with no
// enumeration: not a bound on Reg(O), only the most that bound can give
// up to rounding (m(n, B) is non-decreasing in B).  Lets a caller skip the
// enumeration when it cannot improve a bound already in hand.
bool order_t2_minimum_regulator_ceiling(flint::ArbRef out,
                                        const Order& order,
                                        slong precision) noexcept;
class TestHookAccess;

// Switch that only detail::TestHookAccess (test/test_hook_access.hpp) can
// set.  Off by default and never set by production code; one relaxed atomic
// load per prove_index_bound call that would compute the T2-minimum bound.
class T2MinimumIndexBoundTestSeams {
public:
    // True while armed: prove_index_bound uses only the regulator index
    // bound, as it did before the T2-minimum bound, so a fixture can still
    // reach the primes that bound would skip.
    static bool disabled() noexcept {
        return disabled_.load(std::memory_order_relaxed);
    }
    // True while armed: prove_index_bound evaluates the bound before the
    // scan whatever the regulator index bound, as it did before the
    // deferral below kT2MinimumDeferIndexBound, so a fixture on a small
    // index bound can still check the shortened scan.
    static bool deferral_disabled() noexcept {
        return deferral_disabled_.load(std::memory_order_relaxed);
    }

private:
    friend class TestHookAccess;
    inline static std::atomic<bool> disabled_{false};
    inline static std::atomic<bool> deferral_disabled_{false};
};
bool compact_places(slong& places, EmbeddingContext& embeddings) noexcept;
// Row i is the product-mode log embedding of generators[i] at `precision`.
// A non-null `memo` (see FactoredLogMemo) only reuses rows a fresh call
// would compute; the matrix and the failures are those of a null `memo`.
bool compact_log_matrix(flint::ArbMat& out,
                        EmbeddingContext& embeddings,
                        FactoredElementSpan generators,
                        slong precision,
                        FactoredLogMemo* memo = nullptr) noexcept;
bool compact_regulator_from_log_matrix(flint::ArbRef out,
                                       const flint::ArbMat& logs,
                                       slong len,
                                       slong places,
                                       slong precision) noexcept;
bool arb_radius_lt_2exp(const flint::Arb& value, slong exponent) noexcept;
// floor of the upper endpoint of subgroup_regulator / regulator_lower_bound,
// an upper bound for the unit index when regulator_lower_bound is a proven
// lower bound for the regulator.  Fails, leaving out unchanged, when either
// input is not finite and positive or when that upper endpoint is below one,
// which contradicts the lower bound.
bool unit_index_bound_from_regulator_quotient(
        flint::FmpzRef out,
        flint::ArbConstRef subgroup_regulator,
        flint::ArbConstRef regulator_lower_bound,
        slong precision) noexcept;
// Ceiling of the upper endpoint of candidate_class_regulator_product /
// analytic_class_regulator_product, a bound for the combined class/unit
// index.  Fails, leaving out unchanged, when either input is not finite and
// positive or when that upper endpoint is below one: the quotient is then
// not consistent with a positive integer index (a positive integer only when
// the analytic value is correct and factor-base generation is proven).
bool class_regulator_index_bound_from_candidate_product(
        flint::FmpzRef out,
        flint::ArbConstRef candidate_class_regulator_product,
        flint::ArbConstRef analytic_class_regulator_product,
        slong precision,
        const DiagnosticsContext* diagnostics) noexcept;
bool class_regulator_index_is_one_from_candidate_product(
        flint::ArbConstRef candidate_class_regulator_product,
        flint::ArbConstRef analytic_class_regulator_product,
        slong precision,
        const DiagnosticsContext* diagnostics) noexcept;
// The decision rule of compact_independent, applied to a ball that encloses
// the Gram determinant det(L L^T) of the log rows L of the generators (places
// columns, degree the field degree), at one working precision.  The rule is
// the reference `_isindependent`: dependent when the ball lies below the lower
// bound (1/r)^r ((21/128) log(n) / n^2)^(2r), r = places - 1, or is exactly
// zero; independent when the ball is positive; otherwise undecided (decided
// false), and the caller doubles the precision.  Fails when degree <= 1 or
// precision <= 0.  Any enclosure of the true determinant gives a sound
// decision, however it was computed.
bool compact_independence_from_gram_determinant(
        bool& decided,
        bool& independent,
        const flint::Arb& determinant,
        slong places,
        slong degree,
        slong precision) noexcept;
// `memo` is passed to compact_log_matrix and does not change the result.
bool compact_independent(bool& independent,
                         EmbeddingContext& embeddings,
                         FactoredElementSpan generators,
                         slong precision,
                         const DiagnosticsContext* diagnostics = nullptr,
                         FactoredLogMemo* memo = nullptr) noexcept;
bool compact_regulator_adaptive(flint::ArbRef out,
                                EmbeddingContext& embeddings,
                                FactoredElementSpan generators,
                                slong start_precision,
                                slong abs_tolerance,
                                const DiagnosticsContext* diagnostics =
                                        nullptr,
                                FactoredLogMemo* memo = nullptr) noexcept;
// Working-precision schedule of compact_regulator_adaptive.  Below
// kCompactRegulatorExtrapolationFloor bits a pass that misses the radius
// target doubles the precision.  From that floor on, the first miss with a
// finite regulator ball extrapolates instead: the ball radius shrinks by
// about one bit per bit of working precision, so the next pass runs at
// precision + shortfall + kCompactRegulatorExtrapolationMargin, where the
// radius is below 2^shortfall times the target, when that is below twice the
// precision.  If that pass also misses, the schedule returns to the doubling
// it skipped (twice the precision before the extrapolation) and only doubles
// afterwards.  The precisions it visits are therefore the doubling sequence
// plus at most one extra pass, and it stops at the same precision cap.  The
// schedule only picks precisions: every accepted regulator still meets the
// radius target at the precision it was computed at.
inline constexpr slong kCompactRegulatorExtrapolationFloor = 128;
inline constexpr slong kCompactRegulatorExtrapolationMargin = 24;
class CompactRegulatorPrecisionSchedule {
public:
    CompactRegulatorPrecisionSchedule(slong start_precision,
                                      slong abs_tolerance) noexcept;
    slong precision() const noexcept { return precision_; }
    // Moves past a pass at precision() that missed the radius target;
    // `regulator` is that pass's ball, or nullptr when it gave none.  Returns
    // false, logging to `diagnostics`, when the precision cap stops the loop.
    bool advance(const flint::Arb* regulator,
                 const DiagnosticsContext* diagnostics) noexcept;

private:
    slong precision_;
    slong cap_;
    slong abs_tolerance_;
    slong resume_precision_ = 0;
    bool extrapolated_ = false;
};
bool compact_independent_from_log_matrix(bool& independent,
                                         const flint::ArbMat& logs,
                                         slong len,
                                         slong places,
                                         slong precision) noexcept;
class TestHookAccess;

// Test entry of the relation-kernel log-matrix word rescaling; only
// detail::TestHookAccess (test/test_hook_access.hpp) can call it.
class RelationKernelRescaleTestEntry {
    friend class TestHookAccess;
    static bool rescale_log_matrix(
            flint::FmpzMatRef rows,
            flint::ArbMatConstRef matrix,
            slong precision,
            slong word_bits) noexcept;
};
slong relation_kernel_native_word_bits() noexcept;
bool transformed_hnf_unit_coefficients_from_regulator_matrix(
        flint::FmpzMat& out,
        const ClassGroupContext& class_group,
        const flint::FmpzMat& witness_coefficients,
        const flint::FmpzMat& integer_coordinates,
        const DiagnosticsContext* diagnostics) noexcept;
bool reduce_relation_coefficients_by_log_lll(
        flint::FmpzMat& coefficients,
        const ClassGroupContext& class_group,
        EmbeddingContext& embeddings,
        slong& precision,
        const DiagnosticsContext* diagnostics) noexcept;
enum class RegulatorPivotOutcome {
    success,
    precision_inconclusive,
    invalid,
};
enum class RegulatorPivotFinishPath {
    independent_unit_preprobe,
    regulator_product,
};
enum class RegulatorPivotFinishAction {
    proceed,
    retry_precision,
    restart_factor_base,
    request_relations,
    failed,
};
struct RegulatorPivotFinishTestResult {
    RegulatorPivotFinishAction action =
            RegulatorPivotFinishAction::failed;
    bool goal_reached_before = true;
    bool goal_reached_after = true;
    slong relation_need_before = 0;
    slong relation_need_after = 0;
    slong analytic_extra_relation_requests_before = 0;
    slong analytic_extra_relation_requests_after = 0;
    slong analytic_finish_precision_before = 0;
    slong analytic_finish_precision_after = 0;
    slong analytic_precision_doublings_before = 0;
    slong analytic_precision_doublings_after = 0;
    slong analytic_precision_inconclusive_before = 0;
    slong analytic_precision_inconclusive_after = 0;
    slong factor_base_restart_requests_before = 0;
    slong factor_base_restart_requests_after = 0;
    bool factor_base_restart_pending_before = false;
    bool factor_base_restart_pending_after = false;
    bool factor_base_restart_allow_past_half_before = false;
    bool factor_base_restart_allow_past_half_after = false;
    bool relation_control_state_unchanged = false;
    bool all_control_state_unchanged = false;
    slong completion_old_need_before = 0;
    slong completion_old_need_after = 0;
    slong completion_dependent_trials_before = 0;
    slong completion_dependent_trials_after = 0;
    slong completion_subfactor_base_trials_before = 0;
    slong completion_subfactor_base_trials_after = 0;
    slong finish_unit_log_rotation_before = 0;
    slong finish_unit_log_rotation_after = 0;
    slong squash_index_before = 0;
    slong squash_index_after = 0;
    slong candidates_tried_before = 0;
    slong candidates_tried_after = 0;
    slong accepted_relations_before = 0;
    slong accepted_relations_after = 0;
    bool finish_unit_log_rotation_active_before = false;
    bool finish_unit_log_rotation_active_after = false;
    bool finish_full_rank_relation_active_before = false;
    bool finish_full_rank_relation_active_after = false;
};
RegulatorPivotOutcome regulator_pivot_unit_indices(
        std::vector<slong>& out,
        const flint::ArbMat& unit_logs,
        const Signature& sig,
        slong rank,
        slong places,
        slong precision,
        std::vector<slong>* pivot_rows_out = nullptr) noexcept;
class TestHookAccess;

// Test entries of the regulator pivot selection; only
// detail::TestHookAccess (test/test_hook_access.hpp) can call them.
class RegulatorPivotTestEntry {
    friend class TestHookAccess;
    static RegulatorPivotOutcome rows(
            std::vector<slong>& out,
            flint::ArbMatConstRef matrix,
            slong precision) noexcept;
    static RegulatorPivotOutcome unit_indices(
            std::vector<slong>& out,
            std::vector<slong>& pivot_rows,
            const flint::ArbMat& unit_logs,
            const Signature& sig,
            slong rank,
            slong places,
            slong precision) noexcept;
};
bool regulator_ubound_lt(const flint::Arb& left,
                         const flint::Arb& right,
                         slong precision) noexcept;
bool evaluated_is_order_unit(const Order& order,
                             const Element& value) noexcept;
// True when an l-th root found in the field may be adjoined to a unit
// group of `order`: always for a known-maximal order (a root of a unit is
// integral), otherwise only when `root` evaluates to an exact unit of
// `order`.  In a non-maximal order O a root may lie in O_K \ O (phi in
// Z[sqrt5]); adjoining it through the trusted unit setter would publish a
// group that is not a subgroup of O^x.  A failed membership computation
// returns false, so callers never adjoin an unchecked root.
bool adjoinable_root_is_order_unit(const Order& order,
                                   const FactoredElement& root) noexcept;

bool validate_relation_kernel_inputs(const Order& order,
                                     const ClassGroupContext& class_group,
                                     EmbeddingContext& embeddings,
                                     slong precision) noexcept;
bool relation_kernel_generator(FactoredElement& out,
                               const Order& order,
                               const ClassGroupContext& class_group,
                               slong index) noexcept;
bool relation_basis(std::vector<FactoredElement>& out,
                    const OrderUnitGroup& group,
                    const FactoredElement& root,
                    flint::FmpzMatConstRef relation,
                    flint::FmpzConstRef exponent) noexcept;
bool kernel_row_divisible(flint::FmpzMatConstRef kernel_rows,
                          slong row,
                          slong len,
                          flint::FmpzConstRef ell) noexcept;
// Kernel rows have either free_rank() columns (exponents of the free
// generators) or, when l divides the torsion order, free_rank() + 1 columns
// whose last entry is the exponent t of the torsion generator zeta, as in
// residue_dlog_proof_kernel.  Sets `has_torsion_column` and returns false
// for any other width.  kernel_row_root takes the l-th root of
// prod u_i^{e_i} * zeta^t, the candidate set of reference
// `compute_candidates_for_saturate`, so a
// unit that is an l-th power only up to torsion is found.  Modulo torsion
// the root r still satisfies r^l = prod u_i^{e_i}, so relation_basis takes
// only the first free_rank() entries of such a row.
bool kernel_rows_torsion_column(bool& has_torsion_column,
                                const OrderUnitGroup& group,
                                flint::FmpzMatConstRef kernel_rows,
                                flint::FmpzConstRef ell) noexcept;
// The proof columns that the stable residue-character proof scan of
// prove_index_bound (saturation.cpp) appends for the rational prime q, one
// per degree-one prime of the group's order over q at which a column is
// available.  Where the roots of the defining polynomial modulo q give the
// degree-one primes (equation orders, and maximal orders whose reduction is
// squarefree), the columns follow the roots in the order the word-size or
// fmpz root finder lists them, which need not be decompose_prime's, and
// each column is saturation_proof_prime_column_at_degree_one_root at the
// root, or saturation_proof_prime_column at the decompose_prime prime over
// that root when the direct evaluation declines; otherwise every column is
// saturation_proof_prime_column at the decompose_prime(order, q, 1) primes,
// in that order.  The column order changes neither the proof condition (an
// empty kernel) nor the kernel of the proof matrix once all columns of q are
// appended.  The two builders take quotient logarithms
// against generators of the order-ell subgroup of (O/P)^x that may differ,
// so the columns of one prime agree up to a unit factor modulo ell, which
// leaves the kernel of the proof matrix unchanged.  Off the root path,
// returns false when decompose_prime fails, and the scan then skips q.  On
// the root path, decompose_prime runs only once a direct evaluation
// declines, and its failure is not reported: the roots whose direct
// evaluation declined get no column, the columns already computed at the
// other roots of q are kept, and the function returns true.  The scan
// itself walks the same columns one at a time (saturation.cpp,
// visit_stable_proof_prime_columns) and stops building them at the column
// that ends it; this function builds them all.  It has no library caller and
// serves only tests, as a seam that exposes the columns; production code
// must use the lazy walk, not this eager form.
bool stable_proof_prime_columns(std::vector<flint::FmpzMat>& columns,
                                const OrderUnitGroup& group,
                                flint::FmpzConstRef q,
                                flint::FmpzConstRef ell) noexcept;
// x^exponent mod f for a monic binomial f = x^degree + f[0] modulo the
// word-size `modulus` (coefficients f[0..degree] reduced, f[degree] = 1,
// f[1..degree-1] = 0, degree >= 1): as x^degree = -f[0] mod f, writing
// exponent = k * degree + j with 0 <= j < degree gives the remainder
// (-f[0])^k x^j, which is written to power[0..degree-1].  Returns false,
// leaving `power` unset, when f is not such a binomial.  The stable proof
// scan's root finder (saturation.cpp) takes its x^((q - 1) / 2) mod g this
// way for binomial g; tests compare it with FLINT's powmod.
bool binomial_x_power_mod(ulong* power,
                          const ulong* f,
                          slong degree,
                          ulong exponent,
                          ulong modulus) noexcept;
// The roots in F_q of the monic binomial g = x^degree + f[0] modulo the odd
// prime q (coefficients f[0..degree] reduced, f[degree] = 1,
// f[1..degree-1] = 0, f[0] != 0, q not dividing degree), in closed form:
// with d = gcd(degree, q - 1), g has a root exactly when
// (-f[0])^((q - 1) / d) = 1, and then exactly d of them, x0 zeta^i for one
// root x0 (from a d-th root of -f[0] by the Adleman-Manders-Miller method,
// saturation.cpp) and zeta = gamma^((q - 1) / d) for the smallest primitive
// root gamma.  The roots are written to `roots` in that order.  Returns
// false, with `roots` empty, when g or q is outside those conditions or a
// step fails, so the caller takes the generic route; the caller guarantees
// that q is prime.  The stable proof scan's root finder takes the roots of
// a binomial reduction this way and checks each one by evaluation.
bool binomial_roots_mod_prime(std::vector<ulong>& roots,
                              const ulong* f,
                              slong degree,
                              ulong q) noexcept;
// The two roots in F_q of the monic quadratic f = x^2 + linear x + constant
// (coefficients reduced modulo q) when they are distinct and nonzero, in
// closed form from the square root of b^2 - 4c, listed in the order FLINT's
// nmod_poly_roots gives for f (its Rabin splits with its fixed random seed,
// replayed through quadratic characters; ascending below 10).  Returns
// false, with `roots` zero, for q = 2 or even, unreduced coefficients,
// constant = 0, or a reduction with a repeated root or no root; the caller
// guarantees that q is prime.  The stable proof scan's root finder takes
// the roots of a degree-two part this way, so it uses the same proof
// columns as with nmod_poly_roots.
bool split_quadratic_roots_mod_prime(std::array<ulong, 2>& roots,
                                     ulong linear,
                                     ulong constant,
                                     ulong q) noexcept;
// The roots r modulo the rational prime q of the defining polynomial of the
// order's field, one for each degree-one prime (q, theta - r), as the stable
// residue-character proof scan of prove_index_bound (saturation.cpp) takes
// them, in its order (ascending for the roots of a binomial reduction found
// in closed form).  Returns false, with `roots` empty, where the scan
// does not take the roots: q not prime, an order that is neither the
// equation order nor maximal, a defining polynomial that is not monic
// integral, or, for a maximal order that is not the equation order, a
// reduction modulo q that is not squarefree.  It serves only tests, as a
// seam for the root finder; `diagnostics` receives its profile events.
bool degree_one_roots_mod_q_for_test(
        std::vector<flint::Fmpz>& roots,
        const Order& order,
        flint::FmpzConstRef q,
        const DiagnosticsContext* diagnostics = nullptr) noexcept;
class TestHookAccess;

// Test-only overrides for the stable residue-character proof scan of
// prove_index_bound (saturation.cpp): a positive max_aux_primes replaces the
// per-scan guard of 2^16 examined primes q, and a nonzero max_q replaces the
// machine-word upper end of the q range; zero means off.  Only
// detail::TestHookAccess (test/test_hook_access.hpp) can set them;
// production code only reads them.  Relaxed atomics so a reader on another
// thread never races with a test setting them.
class StableProofTestSeams {
public:
    static slong max_aux_primes() noexcept {
        return max_aux_primes_.load(std::memory_order_relaxed);
    }
    static ulong max_q() noexcept {
        return max_q_.load(std::memory_order_relaxed);
    }

private:
    friend class TestHookAccess;
    inline static std::atomic<slong> max_aux_primes_{0};
    inline static std::atomic<ulong> max_q_{0};
};
// Outcome of kernel_row_root.  `decided`: `is_power` is set and, when it is
// true, `root` holds an exactly verified l-th root of the row product.
// `undecided`: neither the compact presentation nor the factored fallback
// could decide whether the row product is an l-th power.  `error`: invalid
// arguments, an unusable kernel width, a failure building the row product or
// copying the root, or an error (not an undecided result) from
// compact_unit_presentation_power_root or from the factored fallback
// (detail::factored_element_is_power_si); callers fail closed at once instead
// of treating the row as undecided.  `deferred`: only with
// KernelRowRootMode::defer_undecidable, the row was not tested (see below);
// callers treat it like `undecided`.
enum class KernelRowRootResult : unsigned char {
    error,
    undecided,
    decided,
    deferred,
};
// `attempt` tests every row.  `defer_undecidable` skips the root attempt,
// returning `deferred`, when l >= 3 and the field has degree >= 10 (see
// kKernelRowRootDeferralDegree in relation_kernel.cpp) and the row product
// is not a formal l-th power.  An attempt can end only in a
// non-power, in `undecided`, or in a root of a true l-th power; the stable
// proof step rescans after the first two as after a deferred row, and a
// true l-th power stays in every later character kernel.  So the step uses
// this mode until its first doubling of `stable` for an ell and tests the
// row at a later scan instead.
enum class KernelRowRootMode : unsigned char {
    attempt,
    defer_undecidable,
};
class TestHookAccess;

// Switch that only detail::TestHookAccess (test/test_hook_access.hpp) can
// set.  Off by default and never set by production code; one relaxed atomic
// load per kernel_row_root call that reaches the compact routine.
class KernelRowRootTestSeams {
public:
    // True while armed: kernel_row_root takes the factored fallback whenever
    // the compact routine did not report an error, whether its result was
    // decided or undecided, and the fallback then rejects its arguments,
    // which valid input never does (the compact routine accepted the same
    // ones).
    static bool fallback_error() noexcept {
        return fallback_error_.load(std::memory_order_relaxed);
    }

private:
    friend class TestHookAccess;
    inline static std::atomic<bool> fallback_error_{false};
};
KernelRowRootResult kernel_row_root(
        bool& is_power,
        FactoredElement& root,
        const OrderUnitGroup& group,
        flint::FmpzMatConstRef kernel_rows,
        slong row,
        flint::FmpzConstRef ell,
        CompactFieldModulusCache* field_modulus_cache = nullptr,
        KernelRowRootMode mode = KernelRowRootMode::attempt) noexcept;
// Character kernel of the free generators and, when l divides the torsion
// order, the torsion generator: dlog_proof_rank() columns, as the candidate
// set of reference `compute_candidates_for_saturate`.  This is the kernel of
// the public OrderUnitGroup::residue_dlog_kernel and of the non-proof
// saturation routines.
bool residue_dlog_kernel(flint::FmpzMat& out,
                         const OrderUnitGroup& group,
                         PrimeIdealSpan primes,
                         flint::FmpzConstRef ell) noexcept;
// Character kernel of the free generators only (free_rank() columns).  The
// proof pre-scan uses it for its free-exponent pass.
bool residue_dlog_free_kernel(flint::FmpzMat& out,
                              const OrderUnitGroup& group,
                              PrimeIdealSpan primes,
                              flint::FmpzConstRef ell) noexcept;
// One residue-character column for residue_dlog_kernel: dlog_proof_rank()
// entries, the free generators followed by the torsion generator when l
// divides the torsion order.  All entries use the same character.
bool residue_dlog_character_column(flint::FmpzMat& out,
                                   const OrderUnitGroup& group,
                                   const PrimeIdeal& prime,
                                   flint::FmpzConstRef ell) noexcept;
// Same kernel as residue_dlog_kernel (see OrderUnitGroup in the public
// header); each column always uses the residue-field quotient log.
bool residue_dlog_proof_kernel(flint::FmpzMat& out,
                               const OrderUnitGroup& group,
                               PrimeIdealSpan primes,
                               flint::FmpzConstRef ell) noexcept;
bool dlog_proof_rank(slong& out,
                     const OrderUnitGroup& group,
                     flint::FmpzConstRef ell) noexcept;
bool residue_dlog_proof_matrix(flint::FmpzMat& out,
                               const OrderUnitGroup& group,
                               const PrimeIdeal& prime,
                               flint::FmpzConstRef ell) noexcept;
// Fills the proof_rank x 1 column `out` with the quotient logs of `images`
// (one residue-field element per row, all in `residue_field`) for the
// quotient-log context `quotient_log` set to `ell`: the values
// ResidueFieldQuotientLog::apply returns, with work shared across the column
// on the word-size degree-one path.  Fails when `out` is not images.size() x 1
// or when any entry's apply would fail; on failure `out` may be partly
// written, so a caller must pass a scratch matrix and publish it only on
// success.
bool residue_quotient_log_column(
        flint::FmpzMat& out,
        const std::vector<ResidueFieldElement>& images,
        const ResidueField& residue_field,
        const ResidueFieldQuotientLog& quotient_log,
        flint::FmpzConstRef ell,
        const DiagnosticsContext* diagnostics) noexcept;
class TestHookAccess;

// Test entry for the word-size quotient logs of residue_quotient_log_column
// on its degree-one path (word_quotient_log_resolve in relation_kernel.cpp).
// For each j, `resolved[j]` is set when images[j] (a residue mod p, already
// raised to (p - 1) / ell) equals zeta^i for some i in [0, ell), and then
// logs[j] is the first such i; otherwise logs[j] is 0.  The route (shared walk
// or baby-step giant-step) is chosen as in production.  Returns false, with
// nothing resolved, when p < 2, ell < 2, zeta is not in [1, p), or an image
// is not below p.
class WordQuotientLogsTestEntry {
    friend class TestHookAccess;
    static bool logs(std::vector<ulong>& logs,
                     std::vector<bool>& resolved,
                     const std::vector<ulong>& images,
                     ulong zeta,
                     ulong p,
                     ulong ell) noexcept;
    // word_quotient_log_baby_giant_index_bits(ell) and
    // kWordQuotientLogBabyGiantMaxIndexBits: the index bits of the baby-step
    // table for ell, and the most index bits for which baby-step giant-step
    // is taken.
    static flint_bitcnt_t baby_giant_index_bits(ulong ell) noexcept;
    // The size part of the route predicate: whether ell is large enough and
    // its table small enough for baby-step giant-step.
    static bool baby_giant_size_ok(ulong ell) noexcept;
    static flint_bitcnt_t baby_giant_max_index_bits() noexcept;
};
bool residue_dlog_matrix_direct_degree_one(flint::FmpzMat& out,
                                           const OrderUnitGroup& group,
                                           const PrimeIdeal& prime,
                                           flint::FmpzConstRef ell) noexcept;
bool saturation_proof_prime_column_direct_degree_one(
        flint::FmpzMat& out,
        const OrderUnitGroup& group,
        const PrimeIdeal& prime,
        flint::FmpzConstRef ell) noexcept;
bool saturation_proof_prime_column_at_degree_one_root(
        flint::FmpzMat& out,
        const OrderUnitGroup& group,
        flint::FmpzConstRef p,
        flint::FmpzConstRef root,
        flint::FmpzConstRef ell) noexcept;
// The parts of saturation_proof_prime_column_at_degree_one_root that do not
// depend on the root, kept for its calls at several roots and several
// primes p: the proof rank, which depends on the group and ell; the
// quotient-log setup (cofactor and order-ell generator), which depends on p
// and ell; and, for the word route, the free generators with their distinct
// factors indexed (equal factors shared by several generators are reduced
// and evaluated once), those factors reduced mod p, and the torsion
// generator.  The overload taking a state builds them at its first call,
// rebuilds everything when a call names another ell or a group at another
// address (the group is identified by its address only, so a different
// group built at a reused address is not noticed), and redoes the parts
// that depend on p when a call names another p, so every column, and every
// failure, is that of the overload without a state.  The group must not
// change, and must not be replaced by another at the same address, while a
// state built from it is in use; use a new state for a new group.
class DegreeOneRootColumnState {
public:
    struct Data;

    DegreeOneRootColumnState() noexcept;
    ~DegreeOneRootColumnState() noexcept;

    DegreeOneRootColumnState(const DegreeOneRootColumnState&) = delete;
    DegreeOneRootColumnState& operator=(const DegreeOneRootColumnState&) =
            delete;

    // Built by saturation_proof_prime_column_at_degree_one_root; null
    // until its first call.
    std::unique_ptr<Data> data;
};
bool saturation_proof_prime_column_at_degree_one_root(
        flint::FmpzMat& out,
        const OrderUnitGroup& group,
        flint::FmpzConstRef p,
        flint::FmpzConstRef root,
        flint::FmpzConstRef ell,
        DegreeOneRootColumnState& state) noexcept;
bool dlog_kernel_from_matrix(flint::FmpzMat& out,
                             const flint::FmpzMat& matrix,
                             flint::FmpzConstRef ell) noexcept;
// dlog_kernel_from_matrix(kernel, matrix, ell), computed from `kernel`
// holding dlog_kernel_from_matrix of `matrix` without its last column (any
// value when `matrix` has one column).  The published basis is the same.
bool dlog_kernel_after_append(flint::FmpzMat& kernel,
                              const flint::FmpzMat& matrix,
                              flint::FmpzConstRef ell) noexcept;
bool saturation_prime_usable(const OrderUnitGroup& group,
                             const PrimeIdeal& prime,
                             flint::FmpzConstRef ell) noexcept;
bool saturation_prime_column(flint::FmpzMat& out,
                             const OrderUnitGroup& group,
                             const PrimeIdeal& prime,
                             flint::FmpzConstRef ell) noexcept;
// saturation_prime_column with the residue_dlog_character_column shape.
bool saturation_prime_character_column(flint::FmpzMat& out,
                                       const OrderUnitGroup& group,
                                       const PrimeIdeal& prime,
                                       flint::FmpzConstRef ell) noexcept;
// The bounded saturation passes' prime selector: the same scans as
// OrderUnitGroup::select_saturation_primes (first scan over q = 1 mod ell
// not dividing the order discriminant, degree-one primes only; then every
// residue degree), and so the same primes, with the residue_dlog_kernel
// shape kernel of the selected characters published alongside.
bool select_saturation_primes_with_kernel(PrimeIdealList& out,
                                          flint::FmpzMat& kernel,
                                          const OrderUnitGroup& group,
                                          flint::FmpzConstRef ell,
                                          slong target_len,
                                          flint::FmpzConstRef bound) noexcept;
bool saturation_proof_prime_usable(const OrderUnitGroup& group,
                                   const PrimeIdeal& prime,
                                   flint::FmpzConstRef ell) noexcept;
bool saturation_proof_prime_column(flint::FmpzMat& out,
                                   const OrderUnitGroup& group,
                                   const PrimeIdeal& prime,
                                   flint::FmpzConstRef ell) noexcept;
bool saturation_proof_prime_rank_one_nonzero(bool& nonzero,
                                             const OrderUnitGroup& group,
                                             const PrimeIdeal& prime,
                                             flint::FmpzConstRef ell) noexcept;
bool rank_one_factored_image_nonzero_at_degree_one_root(
        bool& nonzero,
        const FactoredElement& generator,
        flint::FmpzConstRef p,
        flint::FmpzConstRef root,
        flint::FmpzConstRef ell) noexcept;
bool rank_one_factored_image_nonzero_at_degree_one_root_nmod(
        bool& nonzero,
        const FactoredElement& generator,
        ulong p,
        ulong root,
        flint::FmpzConstRef ell) noexcept;
bool saturation_proof_prime_known_rank_one_free_generator_nonzero(
        bool& nonzero,
        const OrderUnitGroup& group,
        const FactoredElement& generator,
        const PrimeIdeal& prime,
        flint::FmpzConstRef ell) noexcept;
bool saturation_proof_prime_known_rank_one_torsion_nonzero(
        bool& nonzero,
        const OrderUnitGroup& group,
        const OrderElement& torsion,
        const PrimeIdeal& prime,
        flint::FmpzConstRef ell) noexcept;
bool copy_selected_primes(PrimeIdealList& out,
                          const Order& order,
                          const std::vector<PrimeIdeal>& selected) noexcept;
// `memo` is passed to set_units and does not change the result.
bool adjoin_verified_dependent_relation(bool& changed,
                                        OrderUnitGroup& out,
                                        const OrderUnitGroup& group,
                                        const FactoredElement& root,
                                        flint::FmpzMatConstRef rel,
                                        slong row,
                                        EmbeddingContext& embeddings,
                                        slong precision,
                                        FactoredLogMemo* memo =
                                                nullptr) noexcept;
bool dependent_relation_bounded_min_denominator(
        bool& recovered,
        FactoredElement& root,
        flint::FmpzMat& rel,
        flint::Fmpz& torsion_exp,
        const OrderUnitGroup& group,
        const FactoredElement& y,
        EmbeddingContext& embeddings,
        flint::FmpzConstRef denominator_bound,
        slong min_denominator,
        slong start_precision,
        slong max_precision,
        bool require_y_root,
        bool require_torsion_exponent) noexcept;
// Denominator filter for the dependent-relation scan at `precision`:
// possible is false when no m in 1..denominator_bound can give integers in
// every ball of m * coordinate (the scan's integer test, rounding included),
// and otherwise every such m is a multiple of step.  step is the lcm of the
// denominators of the simplest rationals in those coordinate balls that are
// narrow enough to determine them (step 1 when none is).
bool dependent_relation_denominator_step(bool& possible,
                                         slong& step,
                                         const flint::ArbMat& coordinates,
                                         slong denominator_bound,
                                         slong precision) noexcept;
// Candidate relation (-a_1, ..., -a_r, m) with a_i / m the simplest
// rational inside coordinate ball i and m <= denominator_bound, following
// reference Unit/Relation.jl `_find_rational_relation!`.  found is false when
// the balls do not determine such a candidate at this precision.  The
// candidate is unverified.
bool dependent_relation_rational_candidate(bool& found,
                                           flint::FmpzMat& candidate,
                                           const flint::ArbMat& coordinates,
                                           slong denominator_bound) noexcept;
bool dependent_relation_bounded_with_inverse(
        bool& recovered,
        FactoredElement& root,
        flint::FmpzMat& rel,
        flint::Fmpz& torsion_exp,
        const OrderUnitGroup& group,
        const FactoredElement& y,
        EmbeddingContext& embeddings,
        const flint::ArbMat& inverse_cutoff,
        flint::FmpzConstRef denominator_bound,
        slong precision,
        bool require_y_root,
        bool require_torsion_exponent) noexcept;
bool set_initial_relation_kernel_units(OrderUnitGroup& out,
                                       const Order& order,
                                       const ClassGroupContext& class_group,
                                       EmbeddingContext& embeddings,
                                       slong precision) noexcept;
bool relation_kernel_independent_unit_count(slong& out,
                                            const Order& order,
                                            const ClassGroupContext& class_group,
                                            EmbeddingContext& embeddings,
                                            slong precision) noexcept;
bool relation_coefficients_log_matrix(
        flint::ArbMat& out,
        const ClassGroupContext& class_group,
        EmbeddingContext& embeddings,
        const flint::FmpzMat& coefficients,
        slong precision,
        const DiagnosticsContext* diagnostics) noexcept;
class TestHookAccess;

// Test entry of the bounded best-denominator rational reconstruction; only
// detail::TestHookAccess (test/test_hook_access.hpp) can call it.
class FmpqBestDenominatorTestEntry {
    friend class TestHookAccess;
    static bool bounded(flint::Fmpq& out,
                        flint::FmpqConstRef value,
                        flint::FmpzConstRef max_denominator) noexcept;
};
bool reduced_regulator_from_coordinates(
        flint::ArbRef out,
        const flint::ArbMat& coordinates,
        flint::ArbConstRef regulator_multiple,
        flint::ArbConstRef z,
        flint::FmpzMat* integer_coordinates_out,
        slong precision,
        const DiagnosticsContext* diagnostics) noexcept;
bool hnf_regulator_multiple_from_basis(
        flint::ArbRef out,
        const flint::ArbMat& basis,
        slong degree,
        slong precision) noexcept;
// The kernel rows that hnf_unit_log_matrix takes, with or without a finish
// workspace (a workspace caches the same rows per sync; it keeps
// no HNF transform).
enum class HnfUnitLogKernel : unsigned char {
    // The rows the unit witnesses are composed from, for logs that are
    // combined with those witnesses: hnf_unit_witness_coefficients without
    // a workspace, the workspace's witness rows with one.
    witness,
    // hnf_unit_finish_coefficients: the analytic finish's unit count and
    // regulator product only, which do not depend on the kernel basis.
    finish,
};
// `kernel` selects the rows of the unit-log matrix built here (not of a
// probe's): witness when `unit_matrix_out` is combined with the witness
// rows, finish for the analytic finish's regulator product.
RegulatorPivotOutcome
hnf_class_regulator_product_and_unit_matrix(
        flint::ArbRef out,
        slong* independent_count_out,
        const Order& order,
        const ClassGroupContext& class_group,
        EmbeddingContext& embeddings,
        flint::ArbConstRef analytic_hR,
        flint::FmpzMat* unit_matrix_out,
        flint::Arb* regulator_out,
        HnfFinishWorkspace* workspace,
        slong precision,
        HnfUnitLogKernel kernel,
        const HnfUnitPivotProbe* probe = nullptr) noexcept;
bool factored_units_from_relation_coefficients(
        std::vector<FactoredElement>& out,
        const ClassGroupContext& class_group,
        const flint::FmpzMat& coefficients,
        const DiagnosticsContext* diagnostics) noexcept;
bool unit_log_row_sums_are_small(const flint::ArbMat& logs,
                                         slong precision) noexcept;
bool unit_log_row_sums_are_small(
        const std::vector<FactoredElement>& units,
        EmbeddingContext& embeddings,
        slong precision) noexcept;
bool unit_regulator_matches_reconstruction(
        flint::ArbConstRef actual_regulator,
        flint::ArbConstRef expected_regulator,
        slong precision) noexcept;
bool unit_regulator_matches_reconstruction(
        const OrderUnitGroup& units,
        flint::ArbConstRef expected_regulator,
        slong precision) noexcept;
bool publish_validated_hnf_units(
        OrderUnitGroup& out,
        const Order& order,
        std::vector<FactoredElement>& units,
        EmbeddingContext& embeddings,
        flint::ArbConstRef expected_regulator,
        slong rank,
        slong precision,
        const flint::Fmpz* cached_torsion_order,
        const OrderElement* cached_torsion_generator) noexcept;
bool hnf_unit_log_matrix(flint::ArbMat& out,
                              const ClassGroupContext& class_group,
                              EmbeddingContext& embeddings,
                              HnfFinishWorkspace* workspace,
                              slong precision,
                              HnfUnitLogKernel kernel) noexcept;
// The HNF unit-log matrix and regulator pivot selection that one
// hnf_independent_unit_count call derived.  When the class group, the
// embeddings and the precision are unchanged, hnf_class_regulator_product
// takes them instead of rebuilding the matrix and repeating the pivot
// elimination: both are deterministic in those inputs, so the product
// sees the same matrix and the same selected columns.
//
// A probe with lazy_subset set is instead the analytic finish's
// relation-subset probe (apply_analytic_finish_check): its unit_logs rows
// are the logs of a kernel basis of a subset of the stored relations, so
// they span a sublattice of the full unit lattice (of index k >= 1) and are
// not in the coordinates of the full relation kernel.  Only
// hnf_class_regulator_product (HnfUnitLogKernel::finish, with no unit
// matrix and no regulator output) takes such a probe; every other use is
// refused.
struct HnfUnitPivotProbe {
    flint::ArbMat unit_logs{0, 0};
    std::vector<slong> selected;
    slong precision = 0;
    slong relation_count = -1;
    slong relation_rank = -1;
    bool valid = false;
    bool lazy_subset = false;

    void clear() noexcept {
        lazy_subset = false;
        unit_logs = flint::ArbMat(0, 0);
        selected.clear();
        precision = 0;
        relation_count = -1;
        relation_rank = -1;
        valid = false;
    }
};

RegulatorPivotOutcome hnf_independent_unit_count(
        slong& out,
        const Order& order,
        const ClassGroupContext& class_group,
        EmbeddingContext& embeddings,
        HnfFinishWorkspace* workspace,
        slong precision,
        HnfUnitPivotProbe* probe_out = nullptr) noexcept;
bool set_hnf_units(OrderUnitGroup& out,
                        const Order& order,
                        const ClassGroupContext& class_group,
                        EmbeddingContext& embeddings,
                        flint::ArbConstRef analytic_hR,
                        HnfFinishWorkspace* workspace,
                        slong precision) noexcept;
bool set_hnf_compact_relation_units(
        CompactRelationUnitGroup& out,
        const Order& order,
        const ClassGroupContext& class_group,
        EmbeddingContext& embeddings,
        flint::ArbConstRef analytic_hR,
        HnfFinishWorkspace* workspace,
        slong precision) noexcept;
RegulatorPivotOutcome hnf_class_regulator_product(
        flint::ArbRef out,
        slong& independent_count,
        const Order& order,
        const ClassGroupContext& class_group,
        EmbeddingContext& embeddings,
        flint::ArbConstRef analytic_hR,
        HnfFinishWorkspace* workspace,
        slong precision,
        const HnfUnitPivotProbe* probe = nullptr) noexcept;

namespace relation_search {

// Test entry of the regulator pivot finish action; only
// detail::TestHookAccess (test/test_hook_access.hpp) can call it.
class RegulatorPivotFinishTestEntry {
    friend class detail::TestHookAccess;
    static RegulatorPivotFinishTestResult finish(
            RegulatorPivotFinishPath path,
            RegulatorPivotOutcome outcome,
            slong independent_count,
            slong target_rank,
            bool factor_base_restart_available,
            slong analytic_finish_precision,
            slong analytic_precision_doublings) noexcept;
};

}  // namespace relation_search

}  // namespace detail

}  // namespace silex
