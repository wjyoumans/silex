#pragma once

#include <array>
#include <cstddef>

#include <silex/class_group.hpp>
#include <silex/order_unit.hpp>

#include "../class_group/factor_base_honesty_failure_internal.hpp"
#include "../class_group/relation_search_budget_internal.hpp"
#include "../factor_base/generation_different_route_internal.hpp"

namespace silex::detail {

class AnalyticClassRegulatorCache;
struct CyclotomicGaloisImages;
struct PrimeDecompositionCache;

struct RelationFactorBasePlan;
struct ZetaBfResidueDegreeCache;

enum class ClassUnitStage : unsigned char {
    none = 0,
    factor_base_bound,
    factor_base_construction,
    relation_scheduling,
    relation_collection,
    matrix_hnf_publication,
    class_group_publication,
    unit_extraction,
    regulator_computation,
    saturation,
    analytic_bf_zeta_validation,
    relation_extension,
    certification,
    final_result_publication,
    total,
    count,
};

enum class NativeFactorBaseBoundStrategy : unsigned char {
    none = 0,
    requested = 1,
    relation_completion = 2,
    grh = 3,
};

enum class NativeFactorBaseStrategy : unsigned char {
    none = 0,
    complete = 1,
    relation_completion = 2,
    norm_bounded = 3,
};

enum class NativeRelationStrategy : unsigned char {
    none = 0,
    native_experimental = 1,
    relation_completion_prepass = 3,
    relation_completion_table = 4,
    lll = 5,
    // grh real quadratic maximal orders: the binary-form relation search of
    // docs/specs/real-quadratic-forms.md inside the LLL route's class/unit
    // loop (compute_with_relation_class_group_), with its units.
    real_quadratic_forms = 6,
};

enum class NativeUnitStrategy : unsigned char {
    none = 0,
    rank_zero = 1,
    quadratic_rank_one = 2,
    class_relation = 4,
    hnf = 5,
};

enum class NativeContinuationStrategy : unsigned char {
    none = 0,
    native_target_growth = 1,
    lll = 2,
    regulator_multiple_reconstruction = 3,
};

enum class NativeValidationStrategy : unsigned char {
    none = 0,
    shared_exact = 1,
};

struct ClassUnitExecutionPolicy {
    bool selected = false;
    slong degree = 0;
    slong unit_rank = -1;
    slong discriminant_bits = 0;
    flint::Fmpz selected_factor_base_bound;
    // grh policy only: the GRH generation bound min(BDF, Bach), or Bach's
    // bound alone when the BDF criterion cannot be computed or decided,
    // before the selected bound is doubled to reach the minimum factor-base
    // size.
    // Under GRH every prime ideal of norm at most this bound generates the
    // class group; zero on every other policy.
    flint::Fmpz grh_generation_bound;
    // grh policy only: the theorem that gave grh_generation_bound, bdf
    // (Belabas-Diaz y Diaz-Friedman 2008, Cor 2.2) or bach (Bach 1990,
    // Thm 4); none on every other policy.
    ClassGroupGenerationBasis grh_generation_basis =
            ClassGroupGenerationBasis::none;
    NativeFactorBaseBoundStrategy factor_base_bound =
            NativeFactorBaseBoundStrategy::none;
    NativeFactorBaseStrategy factor_base = NativeFactorBaseStrategy::none;
    NativeRelationStrategy relations = NativeRelationStrategy::none;
    NativeUnitStrategy units = NativeUnitStrategy::none;
    NativeContinuationStrategy continuation =
            NativeContinuationStrategy::none;
    NativeValidationStrategy validation = NativeValidationStrategy::none;
};

inline constexpr std::size_t kClassUnitStageCount =
        static_cast<std::size_t>(ClassUnitStage::count);

struct ClassUnitTransactionReport {
    ClassUnitStage failure_stage = ClassUnitStage::none;
    const char* failure_reason = nullptr;
    std::array<double, kClassUnitStageCount> timing_ms{};
    std::array<bool, kClassUnitStageCount> timing_recorded{};
    ClassUnitExecutionPolicy policy{};
    CertificationMode class_group_certification =
            CertificationMode::unknown;
    CertificationMode unit_group_certification =
            CertificationMode::unknown;
    ProofState unit_proof_status = ProofState::not_checked;
    ProofState regulator_proof_status = ProofState::not_checked;
    bool final_result_published = false;
    // The unwitnessed required prime that ended the most recent class-group
    // candidate computation or extension, if the relation-search honesty
    // checkpoint ended it with no factor-base restart left.  Cleared when
    // each attempt starts; read only to name a failed transaction's reason.
    FactorBaseHonestyFailure factor_base_honesty_failure{};
    // Name (a static string) of the last unit-group validation outcome of
    // the candidate computation, or nullptr when validation never ran.  Read
    // only to describe a class_unit_computation_failed transaction.
    const char* last_validation_outcome = nullptr;
    // Whether the most recent class-group candidate attempt ended because its
    // factor base had more generators than the relation modules allow
    // (kRelationModuleMaxColumns, relation_module_limits_internal.hpp).
    // Set when a base build refuses an oversized base, cleared when a later
    // base build within the same attempt passes the limit, and cleared with
    // factor_base_honesty_failure; read only to name a failed transaction's
    // reason.
    bool factor_base_size_limit_exceeded = false;
    // The search cap (candidate or relation budget) that stopped the
    // relation search and so ended the class/unit computation: set only
    // where the computation fails because of it, none otherwise; read only
    // to name a failed transaction's reason and detail.  grh: the tentative
    // candidate, a refused continuation slice, or a continuation slice that
    // added no relation.  proven: the computation gives up after a cap
    // stopped one of its relation searches or refused it a larger
    // relation-kernel target
    // (ClassUnitTransactionContext::relation_search_budget_cap_reached).
    RelationSearchBudgetCap relation_search_budget_cap =
            RelationSearchBudgetCap::none;

    void reset() noexcept;
    void record_timing(ClassUnitStage stage, double elapsed_ms) noexcept;
};

// proven_generation_requirement(bound, route, order) of the most recently
// evaluated order of a class/unit transaction, kept so that later
// factor-base builds of the same order reuse it; a build of another order
// evaluates and replaces it (ClassGroupContext::record_factor_base_generation_).
// The requirement depends only on the order, which `order` holds; nothing is
// kept while `order` is undefined.
struct TransactionGenerationRequirement {
    Order order;
    flint::Fmpz bound;
    GenerationDifferentRoute route = GenerationDifferentRoute::none;
};

// The most recent passed relation-search factor-base honesty scan (the
// be_honest checkpoint, relation_search_driver.cpp:apply_honesty_check) of a
// class/unit transaction: a copy of the factor base it scanned, the active
// factor-base bound, and the required generation bound.  A later candidate
// context of the same transaction whose installed base is equal to `base`
// (FactorBase::equal: same order, same prime ideals in the same positions)
// at the same two bounds takes the verdict instead of scanning again.  A
// passed scan is a property of the order, that prime list and the required
// bound alone: every witness it accepts is an exact check that a prime ideal
// of norm at most the required bound lies in the subgroup the base generates
// (factor_base_honesty.cpp), and the seed, sub-factor base and search caps
// steer only which witnesses are found.  Failed scans are not kept.  Nothing
// is kept while `base` is undefined.
struct TransactionFactorBaseHonesty {
    FactorBase base;
    flint::Fmpz active_bound;
    flint::Fmpz required_bound;
};

struct ClassUnitTransactionContext {
    ClassUnitTransactionReport& audit;
    RelationFactorBasePlan* relation_factor_base_plan = nullptr;
    flint::Fmpz imaginary_quadratic_exact_order_discriminant;
    flint::Fmpz imaginary_quadratic_exact_order;
    bool imaginary_quadratic_exact_order_valid = false;
    bool defer_relation_saturation_until_units = false;
    // The certification the transaction was asked for (grh or proven); the
    // relation search's options carry unknown inside a transaction.
    CertificationMode requested_certification = CertificationMode::unknown;
    TransactionGenerationRequirement generation_requirement{};
    // grh policy only: the norm-bounded factor base grh_factor_base_bound
    // built at the selected bound while choosing it, and that bound.  The
    // strict search-base build at that bound takes the base over instead of
    // decomposing every rational prime again (see
    // grh_norm_bounded_base_for); it is left empty once taken.
    FactorBase* grh_norm_bounded_base = nullptr;
    const flint::Fmpz* grh_norm_bounded_base_bound = nullptr;
    TransactionFactorBaseHonesty factor_base_honesty{};
    // The cap (candidate or relation budget) that most recently stopped a
    // relation search of this run short of its goal, or refused the proven
    // computation a larger relation-kernel target; none while no cap has.
    // Written through note_relation_search_budget_cap; read only where the
    // proven class/unit computation gives up, to name its failure
    // (ClassUnitTransactionReport::relation_search_budget_cap).
    RelationSearchBudgetCap relation_search_budget_cap_reached =
            RelationSearchBudgetCap::none;
    // True for the grh transaction's first attempt on the small-field base
    // (GrhSmallFieldBase) only.  After a failed grh validation with a small
    // index bound, that attempt saturates its units at small primes and
    // repeats the validation (compute_with_relation_class_group_).
    bool grh_small_field_attempt = false;
    // grh small-field attempt and its Galois-image retry only
    // (grh_small_field_rank_neutral_relation_limit of the attempt's relation
    // budget): how many relations stored while the relation rank was below
    // the generator count, that did not raise it, the relation search may
    // leave out of the relation cap max_relations (relation_candidate.cpp,
    // relation_left_out_of_cap).  Zero, none, on every other run.
    slong grh_small_field_rank_neutral_relation_limit = 0;
    // Set by the attempt's class/unit loop (compute_with_relation_class_group_)
    // when a grh small-field attempt stops at a relation-search stall with a
    // unit group of less than full rank; read by
    // compute_class_unit_transaction to choose the Galois-image retry.
    bool grh_small_field_rank_stalled = false;
    // grh small-field first attempt only, when the Galois-image retry is
    // possible before the attempt runs (stable base, degree at least
    // kSmallFieldGaloisImageMinDegree): storage, owned by
    // compute_class_unit_transaction, into which
    // grh_small_field_early_rank_stall prepares the automorphism data once;
    // nullptr otherwise and once that call has prepared it.
    CyclotomicGaloisImages* grh_small_field_early_stall_images = nullptr;
    // The attempt's unit extractions that left the unit group below full
    // rank, counted by grh_small_field_early_rank_stall.
    slong grh_small_field_unready_extractions = 0;
    // Set by grh_small_field_early_rank_stall when it prepared the
    // automorphism data; `ready` is true when the preparation succeeded and
    // found automorphisms (prepare_field_automorphism_images, `available`).
    bool grh_small_field_images_prepared = false;
    bool grh_small_field_images_ready = false;
    // The automorphism data of the order (prepare_field_automorphism_images)
    // on the grh small-field Galois-image retry only, nullptr otherwise; not
    // owned.  The LLL route hands it to the relation search's Galois-image
    // step (ClassGroupRelationSearchAccess::small_field_galois_images).
    CyclotomicGaloisImages* grh_small_field_galois_images = nullptr;
    // Storage for the automorphism data of a proven degree-4 order
    // (kProvenGaloisImageDegree) for the relation-completion prepass,
    // nullptr otherwise; not owned.  The prepass fills it
    // (prepare_field_automorphism_images) only when its finish checks stall
    // (kProvenGaloisImageStallStart), and then trims its ideal lists to one
    // prime per Galois orbit and adds the Galois images of its relations
    // (ClassGroupContext::run_relation_production_prepass_route_).
    CyclotomicGaloisImages* proven_prepass_galois_images = nullptr;
    // The analytic hR cache of the running class/unit loop
    // (OrderUnitGroup::compute_with_class_group) and the precision of its
    // validation, set for the loop's duration and nullptr otherwise; not
    // owned.  The grh imaginary quadratic form route at |D| >= 2^34 reads
    // the Belabas-Friedman index-one value through it to decide when its
    // relation lattice is complete, so the validation reuses that value.
    AnalyticClassRegulatorCache* analytic_cache = nullptr;
    slong analytic_cache_precision = 0;
};

// Unit extractions below full rank after which a grh small-field first
// attempt that can take the Galois-image retry stops as rank-stalled
// (grh_small_field_early_rank_stall).  Silex's limit, not the reference's.
// The stop fires at the K-th such extraction, so K must exceed the longest
// run of them in a first attempt that publishes; 6 is the lowest value that
// does.  On the degree 4 to 8 grh class/unit corpus rows measured, that
// longest run is 5, on x^4 - 10x^3 - 6x^2 + 10x + 1 (simplest quartic,
// t = 10); at K = 5 that row stops and pays the retry (+6.7% callgrind
// instructions, and its published output changes), and at K = 4 so
// does t = 6 (+22%).  Lowering K from 8 to 6 changed no published output on
// those rows and, by shortening its discarded first attempt, cut x^4 - 7,
// the one corpus row that takes the retry, from 46.3M to 39.8M callgrind
// instructions.  The margin is one extraction: a change to the relation search that
// lengthens a publishing row's run to K makes that row pay the retry
// (test_grh_small_field_early_stall_margin pins it).
inline constexpr slong kGrhSmallFieldEarlyStallExtractions = 6;

// Primes of the order bound on |Aut(K)| (field_automorphism_order_bound_
// prefix) that compute_class_unit_transaction tests before the grh
// small-field first attempt, to find a non-normal field with automorphisms
// that runs the Galois-image retry directly.  Silex's cost limit, not the
// reference's: the check runs on every transaction that can take the retry
// and tests all its primes on a normal field, at about 14k callgrind
// instructions a prime on a quartic.  Fewer primes only make the check
// decline more often, never fire where the reference's 15-prime bound
// would not.
inline constexpr slong kGrhSmallFieldDirectRetryBoundPrimes = 3;

// Called by the grh class/unit loop (compute_with_relation_class_group_)
// after each unit extraction that leaves the unit group below full rank.
// True when the attempt is to stop now as rank-stalled: `context` is a grh
// small-field first attempt with grh_small_field_early_stall_images set,
// this is its kGrhSmallFieldEarlyStallExtractions-th such extraction, and
// prepare_field_automorphism_images, run here once into that storage, finds
// automorphisms.  It then sets grh_small_field_rank_stalled, and the
// transaction runs the Galois-image retry with the prepared data.  Only the
// K-th extraction prepares; from then on the call returns false.  Not
// inline, so the loop pays one call per below-rank extraction and nothing
// else.  See compute_class_unit_transaction for why stopping changes no
// published value.
bool grh_small_field_early_rank_stall(
        ClassUnitTransactionContext* context,
        const Order& order,
        const DiagnosticsContext* diagnostics) noexcept;

// True when the next grh_small_field_early_rank_stall call on `context`
// would be its kGrhSmallFieldEarlyStallExtractions-th, the one that can stop
// the attempt.  The grh class/unit loop does not let the unit-rank precheck
// (relation_unit_rank_short) skip the extraction of that round, so the
// attempt stops only after an extraction below full rank.
inline bool grh_small_field_early_rank_stall_due(
        const ClassUnitTransactionContext* context) noexcept {
    return context != nullptr &&
           context->grh_small_field_early_stall_images != nullptr &&
           context->grh_small_field_unready_extractions >=
                   kGrhSmallFieldEarlyStallExtractions - 1;
}

// Notes in the run `context`, if any, that `cap` stopped one of its
// relation searches (no change for none).
inline void note_relation_search_budget_cap(
        ClassUnitTransactionContext* context,
        RelationSearchBudgetCap cap) noexcept {
    if (context != nullptr && cap != RelationSearchBudgetCap::none) {
        context->relation_search_budget_cap_reached = cap;
    }
}

inline bool uses_class_unit_kernel(
        const ClassUnitTransactionContext* context) noexcept {
    return context != nullptr &&
           context->audit.policy.selected &&
           (context->audit.policy.relations ==
                    NativeRelationStrategy::lll ||
            context->audit.policy.relations ==
                    NativeRelationStrategy::real_quadratic_forms);
}

// The base kept in `context` by grh_factor_base_bound when it can stand in
// for FactorBase::build_prime_ideal_norm_bounded(bound) on `order`: it is
// defined, belongs to the same order data, and was built at exactly
// `bound`.  nullptr otherwise.
FactorBase* grh_norm_bounded_base_for(
        ClassUnitTransactionContext* context,
        const Order& order,
        flint::FmpzConstRef bound) noexcept;

class ClassUnitTransactionAccess {
public:
    static void set_run_context(
            ClassGroupContext& context,
            ClassUnitTransactionContext* run_context) noexcept;
    // Records the validation outcome name (static string) in the run
    // context's report, if any.
    static void record_validation_outcome(ClassGroupContext& context,
                                          const char* outcome_name) noexcept;
    static ZetaBfResidueDegreeCache*
    relation_factor_base_plan_residue_degrees(
            ClassGroupContext& context,
            const Order& order) noexcept;
    // True when `context` runs inside a proven class/unit transaction.
    static bool proven_run(const ClassGroupContext& context) noexcept;
};

const char* class_unit_stage_name(ClassUnitStage stage) noexcept;
// The failure_reason of a transaction whose class/unit computation failed:
// factor_base_size_limit_exceeded when the last candidate attempt ended
// because its factor base exceeded the relation module size limit,
// factor_base_honesty_unwitnessed when it ended at an unwitnessed required
// prime with no factor-base restart left,
// relation_search_budget_exhausted when a candidate or relation cap
// stopped the relation search (relation_search_budget_cap), otherwise
// class_unit_computation_failed.
const char* class_unit_computation_failure_reason(
        const ClassUnitTransactionReport& audit) noexcept;
bool native_hnf_unit_strategy_for_signature(
        slong degree,
        slong unit_rank) noexcept;
// Largest degree on which a grh transaction first tries the small-field
// factor base (GrhSmallFieldBase).  Silex's limit, not the reference's,
// widened from 8 to 12 after a measured gate on the 20 degree 9 to 12 grh
// corpus rows: the callgrind Ir of compute_class_unit_transaction fell
// 13.10% in total, 17 rows publish on a smaller base and none falls back,
// three are 2.6% to 4.3% slower, and class groups, regulator midpoints and
// certification labels are unchanged on all 184 rows measured.  Widened to
// 20, with a guard above kGrhSmallFieldUnguardedMaxDegree (see
// GrhSmallFieldBase), after a measured gate on the 22 degree 13 to 20 grh
// corpus rows; no corpus field of degree 21 to 24 gets a smaller base under
// the guard, so a larger limit would only add its cost.
inline constexpr slong kGrhSmallFieldMaxDegree = 20;

// Largest degree on which the small-field base is taken whenever it is
// smaller than the minimum-size base.  Above it, up to
// kGrhSmallFieldMaxDegree, a field that looks Galois and whose discriminant
// has two or more distinct prime factors keeps the minimum-size base.
inline constexpr slong kGrhSmallFieldUnguardedMaxDegree = 12;

// Largest degree on which the small-field bound is not floored at the proven
// generation requirement (see GrhSmallFieldBase): through it the base is the
// reference's (Buchall_param, buch2.c 2.17.3:3810-3823), so a result on it
// records GRH generation at the GRH bound where the minimum-size base would
// have verified generation unconditionally.  Above it, up to
// kGrhSmallFieldMaxDegree, the floor keeps the minimum-size base's
// generation record.  Silex's limit, not the reference's, which has no
// floor at any degree.
inline constexpr slong kGrhSmallFieldUnflooredMaxDegree = 8;

// True when the maximal order `order`, of degree above
// kGrhSmallFieldUnguardedMaxDegree, keeps the minimum-size base instead of
// a smaller small-field base: the field looks Galois and its discriminant
// has two or more distinct prime factors (for an abelian field, a
// conductor with two or more distinct prime factors).  Silex's measured rule, not the reference's: on the
// measured degree 13 to 20 grh rows of that kind the small-field attempt
// refills its relations for several rounds at an unchanged index bound and
// costs more than the smaller base saves.  grh_factor_base_bound calls it
// only when the small-field bound is below B_min before the nthideal raise,
// and before computing that raise, which costs more.
//
// The two tests are necessary conditions, run cheapest first:
// - |disc| = r^k with k maximal (fmpz_is_perfect_power repeated, since it
//   does not promise the largest k) has one distinct prime factor exactly
//   when r is prime (fmpz_is_probabprime).
// - In a Galois field the Galois group acts transitively on the prime
//   ideals above an unramified p, so they all have the same residue degree;
//   when the monic integral defining polynomial f is squarefree modulo p,
//   those residue degrees are the degrees of the irreducible factors of f
//   modulo p (Dedekind-Kummer).  So f modulo p then has a single
//   distinct-degree class (nmod_poly_factor_distinct_deg).  Four such
//   primes from 101 up are checked; a non-Galois field passes only if all
//   four do.
//
// Either test can misclassify: a probable prime that is composite, a
// non-Galois field whose checked primes all factor into equal degrees, or a
// defining polynomial that is not monic integral (treated as non-Galois).
// That is safe because the answer only chooses between two paths the
// transaction already has.  Keeping the minimum-size base is the path every
// field of degree above kGrhSmallFieldUnguardedMaxDegree took before the
// widening, and the small-field base is the attempt every smaller-degree
// field makes, accepted by the same validation as a minimum-size result
// and falling back to the minimum-size base when it does not publish.  A
// misclassified field runs on the other base, at the other cost, with the
// result contract of that path; the guard adds no outcome of its own.
bool grh_small_field_guard_keeps_minimum_base(const Order& order) noexcept;

// The factor base of the first attempt of a grh class/unit transaction on a
// field of degree 2 to 20 (kGrhSmallFieldMaxDegree): the reference's
// factor-base size rule (Buchall_param, buch2.c 2.17.3:3810-3823: the GRH
// bound LIMC2, raised to nthideal of the degree, :603-637), with no minimum
// ideal count.  Above kGrhSmallFieldUnflooredMaxDegree it is also floored
// at the proven generation requirement when that requirement is at most
// B_min, so that the generation record matches the base built under the
// minimum-size rule; through that degree it is not, and a result on a base
// below R records GRH generation at B_grh.  `bound` is
//   min(B_min, max(B_grh, R', N_n)),
//   R' = R if n > kGrhSmallFieldUnflooredMaxDegree and R <= B_min, else 0,
// where B_grh is the GRH generation bound, B_min the bound
// grh_factor_base_bound selects (B_grh doubled until the base has more than
// 20 prime ideals), R the proven generation requirement
// (proven_generation_requirement), and N_n the reference's nthideal(n), n
// the degree (relation_search::nth_ideal_bound, the computation the proven
// factor-base plan uses; its grouped update over the non-inert primes is not
// in general the norm of the n-th smallest non-inert prime ideal).  The
// attempt is selected only when `bound` < B_min and, at degree 13 to 20
// (above kGrhSmallFieldUnguardedMaxDegree), the field does not look Galois
// with a discriminant of two or more distinct prime factors (Silex's
// measured guard, not the reference's; it only chooses the base, see
// grh_small_field_guard_keeps_minimum_base).  When R > B_min neither
// base reaches R, so both record unconditional generation as unavailable
// and GRH generation at B_grh; the floor is then dropped.  Above
// kGrhSmallFieldUnflooredMaxDegree no attempt is made when R cannot be
// computed.
//
// `base` is FactorBase::build_prime_ideal_norm_bounded(bound), every prime
// ideal in it checked to have positive residue degree.
// `fallback_base_length` is the number of prime ideals of the B_min base,
// the floor of the attempt's relation budget
// (grh_small_field_relation_budget).  The requirement R, when computed, is
// kept for the transaction's builds.
struct GrhSmallFieldBase {
    bool selected = false;
    flint::Fmpz bound;
    FactorBase base;
    slong fallback_base_length = 0;
    bool have_requirement = false;
    flint::Fmpz requirement;
    GenerationDifferentRoute requirement_route =
            GenerationDifferentRoute::none;
};

// Relation budget (max_relations) of the small-field attempt on a base of
// `base_length` prime ideals, for a field of unit rank `unit_rank`:
//   max(L_min, 2 KC + 2 RU + RELSUP),
// where L_min is `fallback_base_length` (the prime ideals of the B_min
// base), KC = `base_length`, RU = `unit_rank` + 1 and RELSUP = 5.  The
// second term is the relation count up to which the reference keeps
// collecting small-norm relations on its base (Buchall_param, buch2.c
// 2.17.3:3905, RELSUP at :28, RU = R1 + R2 at :3785), the count Silex's
// relation search uses for the same cutoff (relation_search_driver.cpp,
// small_norm_relation_cap); the floor L_min keeps every budget at least
// the minimum-size base's prime-ideal count.
slong grh_small_field_relation_budget(slong base_length,
                                      slong fallback_base_length,
                                      slong unit_rank) noexcept;

// Candidates the small-field attempt may test, per relation of its relation budget.  This is a Silex resource
// budget, not a reference rule: it bounds the work of an attempt whose
// candidates keep failing on a small base, independently of the caller's
// max_candidates.  The cap bounds the main relation search and each LLL
// slice.  On the measured degree-two to degree-eight grh rows an LLL slice used at most 4.13 candidates per budgeted relation.
inline constexpr slong kGrhSmallFieldCandidatesPerRelation = 8;

// Candidate budget (max_candidates) of the small-field attempt:
// kGrhSmallFieldCandidatesPerRelation times `relation_budget`, WORD_MAX if
// that overflows.
slong grh_small_field_candidate_budget(slong relation_budget) noexcept;

// Relations the small-field attempt may leave out of its relation budget,
// per relation of that budget: relations stored while the relation rank is
// below the generator count that do not raise it
// (relation_candidate.cpp, relation_left_out_of_cap).  This is a Silex
// bound, not a reference rule.  The reference (Buchall_param, buch2.c
// 2.17.3) uses 2 KC + 2 RU + RELSUP only to stop its small-norm search
// (line 3905), counting every stored relation there, rank-neutral ones
// included (add_rel_i, lines 2349-2356), and then asks for relations until
// `need` is 0: full relation rank (line 4047), full unit rank (line 4061)
// and the compute_R check (`need` reset to 1 at lines 4112 and 4125), with
// no such bound.  With it the attempt stores at most
// (1 + kGrhSmallFieldRankNeutralRelationsPerRelation) times its relation
// budget of relations other than Galois images.  On the measured grh
// class/unit corpus rows the attempt left out at most 1.15 relations per
// budgeted relation.
inline constexpr slong kGrhSmallFieldRankNeutralRelationsPerRelation = 2;

// The small-field attempt's limit on relations left out of its relation
// budget: kGrhSmallFieldRankNeutralRelationsPerRelation times
// `relation_budget`, WORD_MAX if that overflows, and zero for a
// nonpositive budget.
slong grh_small_field_rank_neutral_relation_limit(
        slong relation_budget) noexcept;

// `out` is the GRH generation bound min(BDF, Bach) (Bach's alone when the
// BDF criterion cannot be computed or decided), doubled until the
// norm-bounded factor base has more than the minimum number of primes.
// `generation_bound`, when given, receives the undoubled GRH bound, and
// `generation_basis`, when given, the theorem that gave it (bdf or bach).
// `norm_bounded_base`, when given, receives on success the factor base built
// by build_prime_ideal_norm_bounded(out) for that size test (every prime
// ideal in it checked to have positive residue degree), unless the
// small-field base below is selected; it is left unchanged then, and on
// failure.
//
// `small_field`, when given and the order has degree 2 to
// kGrhSmallFieldMaxDegree, also receives the small-field base of the
// first grh attempt (see GrhSmallFieldBase); it is left unselected
// otherwise, and on failure.  On this path every probe after the first
// only counts the prime ideals of its base
// (FactorBaseBlockAccess::count_prime_ideal_norm_bounded_cached), and the
// B_min base is built only when the small-field base is not selected: the
// selected attempt does not use it, and a fallback from it builds it then
// from `decompositions`.
//
// `decompositions`, when given, is the decomposition cache of the probes
// (PrimeDecompositionCache); it must be empty or come from builds over
// `order`, and afterwards holds an entry for every prime the probes
// reached; a later build at a bound up to `out` reaches no new prime and
// decomposes only the placeholders it keeps.  Without it the probes use a
// cache of their own.
bool grh_factor_base_bound(
        flint::Fmpz& out,
        const Order& order,
        const DiagnosticsContext* diagnostics = nullptr,
        flint::Fmpz* generation_bound = nullptr,
        ClassGroupGenerationBasis* generation_basis = nullptr,
        FactorBase* norm_bounded_base = nullptr,
        GrhSmallFieldBase* small_field = nullptr,
        PrimeDecompositionCache* decompositions = nullptr) noexcept;

bool compute_class_unit_transaction(
        OrderUnitGroup& units,
        ClassGroupContext& class_group,
        const Order& order,
        flint::FmpzConstRef factor_base_bound,
        const ClassGroupComputeOptions& options,
        slong precision,
        ClassUnitTransactionReport& audit) noexcept;

}  // namespace silex::detail
