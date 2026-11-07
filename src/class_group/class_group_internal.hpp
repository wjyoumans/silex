#pragma once

#include <silex/class_group.hpp>
#include <silex/element.hpp>
#include <silex/factored_element.hpp>
#include <silex/flint/arb.hpp>
#include <silex/flint/arb_mat.hpp>
#include <silex/flint/fmpq.hpp>
#include <silex/flint/fmpz.hpp>
#include <silex/flint/fmpz_mod_ctx.hpp>
#include <silex/flint/fmpz_mod_poly.hpp>
#include <silex/flint/fmpz_poly.hpp>
#include <silex/ideal.hpp>
#include <silex/prime_ideal.hpp>

#include <atomic>
#include <cstddef>
#include <vector>

#include "class_group_storage_internal.hpp"
#include "ideal_minkowski_embedding_internal.hpp"

namespace silex {
class EmbeddingContext;
}  // namespace silex

namespace silex::detail {

struct RelationUnitCandidateBatchState;

struct ClassGroupRelationOptions {
    slong coordinate_search_radius = 2;
    slong ideal_search_radius = 1;
    slong target_relation_kernel_units = 0;
    slong post_finite_refinement_phase_budget = 0;
    slong max_candidates = WORD_MAX;
    slong max_relations = WORD_MAX;
    slong relation_saturation_aux_prime_bound = 0;
    slong relation_saturation_max_appends_per_ell = 0;
    ulong zeta_bf_max_cutoff = 0;
    // Relations an extension-only slice of the LLL route
    // (extend_tentative_relations_) collects before it returns, once the
    // tentative class number is known.  The default 2 is the reference
    // `class_group_new_relations_via_lll` stop; only the grh class/unit
    // loop raises it (detail::next_relation_refill_target).  At least 2.
    slong extension_relation_target = 2;
    // Whether an extension-only slice (extend_tentative_relations_) marks
    // the refill phase, in which the keep_nonduplicate append on fields of
    // degree at most 3 drops a stored row plus or minus a stored single-prime
    // row with a torsion quotient (refill_relation_phase).  Only the grh
    // class/unit loop sets it.
    bool refill_pair_torsion_skip = false;
    CertificationMode requested_certification = CertificationMode::unknown;
    const DiagnosticsContext* diagnostics = nullptr;
};

inline ClassGroupRelationOptions class_group_relation_options(
        const Order& order,
        const ClassGroupComputeOptions& requested) noexcept {
    ClassGroupRelationOptions options;
    if (order.degree() >= 3) {
        options.ideal_search_radius = 12;
    }
    options.max_candidates = requested.max_candidates;
    options.max_relations = requested.max_relations;
    options.relation_saturation_aux_prime_bound =
            requested.relation_saturation_aux_prime_bound;
    options.relation_saturation_max_appends_per_ell =
            requested.relation_saturation_max_appends_per_ell;
    options.zeta_bf_max_cutoff = requested.zeta_bf_max_cutoff;
    options.requested_certification = requested.requested_certification;
    options.diagnostics = requested.diagnostics;
    return options;
}

// The class number h(D) of the imaginary quadratic maximal order of
// fundamental discriminant D < 0 with |D| < 2^63: counted from the reduced
// forms for |D| < 2^54, from Dirichlet's class number formula with a
// rigorous L(1, chi_D) enclosure (imaginary_quadratic_class_number_analytic)
// above.  A non-fundamental D is listed by FLINT qfb_reduced_forms below
// 2^44 and refused from 2^44 on (the formula's L(1, chi_D) enclosure assumes
// a primitive chi_D).  Returns false, leaving `out` unspecified, if no route
// gives h(D).
bool imaginary_quadratic_class_number(
        flint::FmpzRef out,
        flint::FmpzConstRef discriminant) noexcept;

// Test controls and record of the steps of
// `imaginary_quadratic_class_number_analytic`.
struct ImaginaryQuadraticClassNumberAudit {
    // When true, the first step uses `first_log2_tolerance` (at most zero)
    // in place of the tolerance sized for h(D), so a test can make that step
    // fail to isolate h(D).
    bool override_first_log2_tolerance = false;
    slong first_log2_tolerance = 0;
    // The step that gave h(D): 0 for the tolerance sized for h(D), 1 and 2
    // for FLINT's precision mapping at the bit length of |D| plus 32 and at
    // twice that; -1 when none did.
    int step = -1;
};

// h(D) for a fundamental discriminant D < -4 with |D| < 2^63 from
// h(D) = sqrt|D| L(1, chi_D) / pi, returned only when the ball enclosing it
// contains exactly one integer; false otherwise.  D is not checked to be
// fundamental.  `audit`, when given, is used and updated as described above.
bool imaginary_quadratic_class_number_analytic(
        flint::FmpzRef out,
        flint::FmpzConstRef discriminant,
        ImaginaryQuadraticClassNumberAudit* audit = nullptr) noexcept;

// Test controls and record of the steps of
// `real_quadratic_class_regulator_product_for_index_test`.
struct RealQuadraticIndexTestAudit {
    // When true, the first step evaluates L(1, chi_D) at
    // `first_afe_precision` bits (no first step when it is not positive) in
    // place of the precision sized for the index-one test, so a test can
    // make that step fail to decide.
    bool override_first_afe_precision = false;
    slong first_afe_precision = 0;
    // The step whose ball was returned: 0 for the precision sized for the
    // index-one test, 1 for the default precision
    // (quadratic_residue_afe_precision), 2 for twice that; -1 when none.
    int step = -1;
};

// The unconditional analytic hR of `order` for the index-one test against
// `candidate_hR` (class_regulator_index_is_one_from_candidate_product at
// `precision`), through the quadratic L(1, chi_D) route of
// zeta_class_regulator_product_with_diagnostics.  For a real quadratic
// order with a finite positive candidate, L(1, chi_D) is evaluated first at
// the precision sized for that test (see kRealQuadraticIndexTestAfePrecision
// in class_group.cpp), and that ball is returned when the test passes on
// it; otherwise at the default precision, and, while the test is undecided
// there (the quotient contains 1 and its upper endpoint is not below 2), at
// twice the default precision.  Any other order, or a null candidate, takes
// the default precision alone, which is the evaluation made before the
// ladder.  True, with the ball in `out`, exactly when an unconditional ball
// was obtained; false when the default step is not unconditional or fails,
// leaving `out` untouched.  `audit`, when given, is used and updated as
// described above.
bool real_quadratic_class_regulator_product_for_index_test(
        flint::ArbRef out,
        const Order& order,
        const flint::Arb* candidate_hR,
        slong precision,
        const DiagnosticsContext* diagnostics,
        RealQuadraticIndexTestAudit* audit = nullptr) noexcept;

struct WitnessedClassRelationHnfBasis {
    flint::FmpzMat rows{0, 0};
    flint::FmpzMat relation_coefficients{0, 0};
    std::vector<FactoredElement> witnesses;
};

enum class ClassGroupIdealRelationWitnessStatus {
    not_started,
    success,
    invalid_input,
    arithmetic_failure,
    factorization_failure,
    verification_failure,
    exhausted,
};

enum class ClassGroupIdealRelationWitnessStage {
    none,
    input_validation,
    direct_factorization,
    ideal_reduction,
    reduced_factorization,
    continuation_setup,
    continuation_enumeration,
    continuation_factorization,
    random_product_construction,
    random_product_enumeration,
    exact_verification,
    search_exhaustion,
};

struct ClassGroupIdealRelationWitnessResult {
    ClassGroupIdealRelationWitnessStatus status =
            ClassGroupIdealRelationWitnessStatus::not_started;
    ClassGroupIdealRelationWitnessStage stage =
            ClassGroupIdealRelationWitnessStage::none;
    slong candidates_tried = 0;
    slong random_products_tried = 0;
    bool used_reduction = false;
    bool used_random_product = false;
};

struct ClassGroupIdealRelationWitnessOptions {
    slong reduction_precision = 200;
    slong max_candidates = 500;
    slong max_candidates_per_ideal = 64;
    slong max_random_products = 8;
    ulong random_seed = UWORD(0x6a09e667f3bcc909);
};

const char* class_group_ideal_relation_witness_status_name(
        ClassGroupIdealRelationWitnessStatus status) noexcept;
const char* class_group_ideal_relation_witness_stage_name(
        ClassGroupIdealRelationWitnessStage stage) noexcept;

bool verify_class_group_ideal_relation_witness(
        const ClassGroupContext& context,
        const Ideal& ideal,
        const FactoredElement& multiplier,
        flint::FmpzMatConstRef factor_base_row) noexcept;
bool factor_base_row_ideal(
        FractionalIdeal& out,
        const FactorBase& base,
        flint::FmpzMatConstRef factor_base_row) noexcept;
bool multiply_factored_element_power_fmpz(
        FactoredElement& accumulator,
        const FactoredElement& base,
        flint::FmpzConstRef exponent) noexcept;
// Multiplies accumulator by base^exponent. Exponents that fit in slong are
// pushed as one factor; larger ones go through
// multiply_factored_element_power_fmpz, which keeps its exponent guard.
bool multiply_element_power_fmpz(FactoredElement& accumulator,
                                 const Element& base,
                                 flint::FmpzConstRef exponent) noexcept;

bool class_group_ideal_relation_continuation_witness(
        ClassGroupIdealRelationWitnessResult& result,
        FactoredElement& multiplier,
        flint::FmpzMatRef factor_base_row,
        const ClassGroupContext& context,
        const Ideal& original_ideal,
        const Ideal& reduced_ideal,
        const Element& reduction_multiplier,
        const ClassGroupIdealRelationWitnessOptions& options = {}) noexcept;

bool class_group_ideal_relation_witness(
        ClassGroupIdealRelationWitnessResult& result,
        FactoredElement& multiplier,
        flint::FmpzMatRef factor_base_row,
        const ClassGroupContext& context,
        const Ideal& ideal,
        const ClassGroupIdealRelationWitnessOptions& options = {}) noexcept;

// Returns whether every irreducible factor of the monic squarefree `poly`
// over Z/pZ has degree at most `threshold`, read from FLINT's
// distinct-degree factorization; false for a constant `poly`.  `poly` must
// be monic and squarefree modulo the prime of `ctx`.
bool compact_squarefree_factor_degrees_within(
        const flint::FmpzModPoly& poly,
        slong threshold,
        const flint::FmpzModCtx& ctx) noexcept;

// Sets `out` to the image of `input` in (Z/pZ)[x]/(modulus), reduced
// modulo `modulus`, where p is the prime of `ctx`: each factor is projected
// and reduced, factors with equal projections have their exponents added,
// and the merged bases are raised to their merged exponents.  Returns false
// when some merged base with a negative merged exponent is not invertible
// modulo `modulus`, or when a factor cannot be projected.
bool compact_modular_project_factored(
        flint::FmpzModPoly& out,
        const FactoredElement& input,
        const flint::FmpzModPoly& modulus,
        const flint::FmpzModCtx& ctx,
        const DiagnosticsContext* diagnostics) noexcept;

// One result of compact_field_modulus_mod_p: whether the defining polynomial
// of the cache's field is usable modulo `prime` for `threshold`, and if so
// its monic reduction with integer coefficients in [0, prime).  An entry
// depends only on the defining polynomial, `prime` and `threshold`.
struct CompactFieldModulusCacheEntry {
    flint::Fmpz prime;
    flint::FmpzPoly modulus;
    slong threshold = 0;
    bool usable = false;
};

// Cache of compact_field_modulus_mod_p results for one number field.
// `field` shares (and so keeps alive) the field data the entries were
// computed for; a lookup for a field without the same data clears the
// cache first.  `entries` is sorted by (threshold, prime), with at most one
// entry per pair.
struct CompactFieldModulusCache {
    NumberField field;
    std::vector<CompactFieldModulusCacheEntry> entries;
};

// Returns the entry of `cache` for (`prime`, `threshold`) over `field`, or
// nullptr on a miss.  `position` receives the entry's index, or on a miss
// the index at which compact_field_modulus_cache_store keeps the order.
// The returned pointer is invalidated by the next store.
const CompactFieldModulusCacheEntry* compact_field_modulus_cache_find(
        std::size_t& position,
        CompactFieldModulusCache& cache,
        const NumberField& field,
        flint::FmpzConstRef prime,
        slong threshold) noexcept;

// Records a result for (`prime`, `threshold`) at `position`, which must come
// from a compact_field_modulus_cache_find miss for the same key with no
// store in between.  `modulus` is read only when `usable` is true.
void compact_field_modulus_cache_store(
        CompactFieldModulusCache& cache,
        std::size_t position,
        flint::FmpzConstRef prime,
        slong threshold,
        bool usable,
        const flint::FmpzModPoly& modulus,
        const flint::FmpzModCtx& ctx) noexcept;

bool compact_first_reduction(
        Ideal& reduced,
        FactoredElement& multiplier,
        const ClassGroupContext& context,
        flint::FmpzMatConstRef decomposition_row,
        const FactoredElement& element,
        slong n,
        slong precision,
        const DiagnosticsContext* diagnostics = nullptr) noexcept;
bool compact_presentation_reduction(
        Ideal& residual_ideal,
        FactoredElement& multiplier,
        const ClassGroupContext& context,
        flint::FmpzMatConstRef decomposition_row,
        const FactoredElement& element,
        slong n,
        slong arb_precision,
        slong short_precision,
        EmbeddingContext* shared_embeddings = nullptr,
        const DiagnosticsContext* diagnostics = nullptr) noexcept;
bool compact_presentation_power_root(
        bool& is_power,
        FactoredElement& root,
        const ClassGroupContext& context,
        flint::FmpzMatConstRef decomposition_row,
        const FactoredElement& element,
        slong n,
        slong arb_precision,
        slong short_precision,
        EmbeddingContext* shared_embeddings = nullptr,
        const DiagnosticsContext* diagnostics = nullptr) noexcept;
// N(remainder_value * scale^n), where remainder_value = prod f^r is the
// evaluation of `remainder` and scale is a rational integer, in a field of
// degree `degree`: prod N(f)^r * scale^(n * degree), by multiplicativity of
// the norm and N(c) = c^degree for c in Q.
// compact_power_root_from_presentation passes it to Element::is_power for the
// expanded element, computing the norm from the factor norms by
// multiplicativity instead of from the expanded element.  Measured compact-path
// norms are small (at most 876 bits on the target rows).  Returns false when a
// factor norm is unavailable or zero.
bool compact_power_input_norm(flint::Fmpq& norm,
                              const FactoredElement& remainder,
                              flint::FmpzConstRef scale,
                              slong n,
                              slong degree) noexcept;
// Outcome of compact_unit_presentation_power_root.  `decided`: `is_power` is
// set and, when it is true, `root` holds an exactly verified n-th root of
// `element`.  `undecided`: the compact presentation could not decide, for
// example because its reduction or the Element::is_power call on the reduced
// remainder gave no answer; callers try their fallback, as before.  `error`:
// invalid arguments (a parent mismatch, n <= 1, a nonpositive precision), a
// working element whose parent copy is undefined, or an order without a basis
// (its working ideal is undefined; OrderUnitGroup::define refuses such an
// order, so no unit group reaches this); the same arguments cannot do better
// on a fallback or a rescan, so callers fail closed at once.  A failure inside the compact helpers stays `undecided`, as before:
// their bool results do not separate an internal error from an inconclusive
// computation.
enum class CompactPowerRootResult : unsigned char {
    error,
    undecided,
    decided,
};

// The prime-ideal power of compact_de_evaluate, for tests: out = prime^exponent
// (exponent >= 0); `handled` is false where that route defers to the generic
// ideal power.
bool prime_ideal_power_for_test(Ideal& out,
                                bool& handled,
                                const PrimeIdeal& prime,
                                slong exponent) noexcept;

class TestHookAccess;

// Switch that only detail::TestHookAccess (test/test_hook_access.hpp) can
// set.  Off by default and never set by production code; a relaxed atomic
// load per compact_unit_presentation_power_root call.
class CompactPowerRootTestSeams {
public:
    // compact_unit_presentation_power_root: true once per arming, when the
    // call should return CompactPowerRootResult::error after its argument
    // checks, as an internal error would.  Reading consumes the arming.
    static bool take_unit_power_root_error() noexcept {
        return unit_power_root_error_.load(std::memory_order_relaxed) &&
               unit_power_root_error_.exchange(
                       false, std::memory_order_relaxed);
    }

private:
    friend class TestHookAccess;
    inline static std::atomic<bool> unit_power_root_error_{false};
};

// Switch that only detail::TestHookAccess (test/test_hook_access.hpp) can
// set.  Off by default and never set by production code; a relaxed atomic
// load per initial relation search of a grh class/unit transaction
// (ClassGroupContext::compute_tentative_candidate_).  While on, that search
// does not run the keep_nonduplicate append's torsion-redundant pair test,
// so a test written against the relation set the search kept before the
// test also ran there keeps reaching the same route.  The refill phase is
// unaffected.
class InitialPairRelationTestSeams {
public:
    static bool initial_pair_test_disabled() noexcept {
        return initial_pair_test_disabled_.load(std::memory_order_relaxed);
    }

private:
    friend class TestHookAccess;
    inline static std::atomic<bool> initial_pair_test_disabled_{false};
};

// Switches that only detail::TestHookAccess (test/test_hook_access.hpp) can
// set.  Off by default and never set by production code; each is a relaxed
// atomic load on a certification route that is not a hot path.  Each makes
// one failure point of a certification route fail, once per arming, after
// the route has already written its certification state, so a test can
// check that the route's transaction restores that state.
class CertificationFailureTestSeams {
public:
    // publish_exact_class_order_proof: fail after the per-ell saturation
    // records of the exact class order have been written.
    static bool take_exact_order_publish_failure() noexcept {
        return exact_order_publish_failure_.load(std::memory_order_relaxed) &&
               exact_order_publish_failure_.exchange(
                       false, std::memory_order_relaxed);
    }

    // try_certify_imaginary_quadratic_from_exact_order: treat the candidate
    // order as different from the exact class number, after the generation
    // check has written.
    static bool take_exact_order_mismatch() noexcept {
        return exact_order_mismatch_.load(std::memory_order_relaxed) &&
               exact_order_mismatch_.exchange(
                       false, std::memory_order_relaxed);
    }

    // try_certify_class_unit_with_zeta_bf: fail after record_zeta_bf_audit_
    // has written the audit record.
    static bool take_zeta_bf_record_failure() noexcept {
        return zeta_bf_record_failure_.load(std::memory_order_relaxed) &&
               zeta_bf_record_failure_.exchange(
                       false, std::memory_order_relaxed);
    }

private:
    friend class TestHookAccess;
    inline static std::atomic<bool> exact_order_publish_failure_{false};
    inline static std::atomic<bool> exact_order_mismatch_{false};
    inline static std::atomic<bool> zeta_bf_record_failure_{false};
};

CompactPowerRootResult compact_unit_presentation_power_root(
        bool& is_power,
        FactoredElement& root,
        const Order& order,
        const FactoredElement& element,
        slong n,
        slong arb_precision,
        slong short_precision,
        const DiagnosticsContext* diagnostics = nullptr,
        CompactFieldModulusCache* field_modulus_cache = nullptr) noexcept;

inline bool valid_certification_request(CertificationMode mode) noexcept {
    return mode == CertificationMode::unknown ||
           mode == CertificationMode::proven;
}

inline bool valid_paired_certification_request(
        CertificationMode mode) noexcept {
    return mode == CertificationMode::grh ||
           mode == CertificationMode::proven;
}

inline bool order_has_quadratic_source_data(const Order& order) noexcept {
    flint::Fmpz radicand;
    return order.parent() != nullptr &&
           order.parent()->backend_kind() == NumberFieldBackendKind::quadratic &&
           order.parent()->quadratic_radicand(flint::FmpzRef(radicand));
}

inline bool order_supports_exact_quadratic_class_certificate(
        const Order& order) noexcept {
    if (order_has_quadratic_source_data(order)) {
        return true;
    }

    flint::Fmpz discriminant;
    return order.parent() != nullptr && order.degree() == 2 &&
           order.discriminant(flint::FmpzRef(discriminant)) &&
           flint::fmpz_sgn(flint::FmpzConstRef(discriminant)) < 0;
}

inline bool prime_to_fractional_ideal(FractionalIdeal& out,
                                      const PrimeIdeal& prime) noexcept {
    if (!same_order_parent(out.parent(), prime.parent())) {
        return false;
    }

    Ideal integral(*out.parent());
    return integral.is_defined() && prime.get_ideal(integral) &&
           out.set_integral(integral);
}

// Replaces `rows` by the basis `fmpz_lll(rows, U, default context)` returns.
void reduce_unit_candidate_kernel(
        flint::FmpzMat& rows,
        const DiagnosticsContext* diagnostics) noexcept;
// Solves `basis * solution = denominator * rhs` for a nonsingular square
// `basis`, returning the result of FLINT's `fmpz_mat_solve_dixon_den` (the
// exact rational solution over its least common denominator).  The Dixon
// prime and the LU factorization of `basis` modulo it are kept in `state`
// and reused while `basis` is unchanged.  Returns false when `basis` is
// singular, and when no reconstruction solves the system exactly (which
// needs wrong cached factors: every returned solution is checked exactly).
bool solve_unit_candidate_system(flint::FmpzMat& solution,
                                 flint::Fmpz& denominator,
                                 RelationUnitCandidateBatchState& state,
                                 flint::FmpzMatConstRef basis,
                                 flint::FmpzMatConstRef rhs,
                                 const DiagnosticsContext* diagnostics =
                                         nullptr) noexcept;
// The saturation of the row lattice of `rows` (r x n, rank r, r <= n):
// reference `Sparse/HNF.jl:saturate`.  Sets `out` to the integral r x n
// solution of L * out = rows, where L is the leading r x r block of
// transpose(hnf(transpose(rows))); forward substitution when L is lower
// triangular with a nonzero diagonal, FLINT's dense solve otherwise.  False
// when `rows` is not of full row rank r <= n; the dense-solve fallback and a
// non-integral solution are defensive only (rows = L * W with W integral).
bool saturate_full_row_rank_lattice(flint::FmpzMat& out,
                                    flint::FmpzMatConstRef rows) noexcept;
// saturate_full_row_rank_lattice without the rank computation, for callers
// whose `rows` have full row rank by construction (asserted in debug
// builds).  Still false when `rows` is empty or has more rows than
// columns; the same matrix as saturate_full_row_rank_lattice otherwise.
bool saturate_full_row_rank_lattice_by_construction(
        flint::FmpzMat& out,
        flint::FmpzMatConstRef rows) noexcept;
bool unit_candidate_witnesses(std::vector<FactoredElement>& out,
                                    RelationUnitCandidateBatchState& state,
                                    const ClassGroupContext& context,
                                    slong add)
        noexcept;
// The extra relation rows (entries of the sorted `extra_indices`) that
// unit_candidate_witnesses reads for `add`, in its selection order: the
// reference `find_candidates` choice of max(10, unit rank) rows plus `add`,
// unused rows first, recycled after every row was used.  Updates the
// selection state (random state and used rows) as that call does.
bool unit_candidate_extra_indices(std::vector<slong>& out,
                                  RelationUnitCandidateBatchState& state,
                                  const std::vector<slong>& extra_indices,
                                  slong unit_rank_value,
                                  slong add) noexcept;
HnfFinishWorkspace* class_group_finish_workspace(
        ClassGroupContext& context) noexcept;
const HnfFinishWorkspace* class_group_finish_workspace(
        const ClassGroupContext& context) noexcept;
bool class_group_finish_torsion(
        const flint::Fmpz*& torsion_order,
        const Element*& torsion_generator,
        const ClassGroupContext& context) noexcept;
// Brings the workspace to the context's relations.  A sync that changes the
// relations fails, leaving the workspace unchanged, unless fmpz_mat_rank of
// all stored relations is the context's relation rank (which can be a
// modular or stale rank); the workspace then records that rank.
bool sync_hnf_finish_workspace(
        HnfFinishWorkspace& workspace,
        const ClassGroupContext& context) noexcept;
// The workspace's kernel rows of the processed relations, computed at most
// once per sync.  When `finish` is not set (the witness rows): a copy of the
// finish rows when a finish kernel was already taken at this sync, and
// otherwise hnf_unit_witness_coefficients; once taken, they are kept until
// the next sync that changes the relations, so the witness logs and the
// witness extraction of one sync use the same rows.  When `finish` is set,
// relation_kernel_phase_rows (the double-precision phase
// with its two exact checks), started from the reduced extension the
// workspace kept from its previous finish kernel and extended by the
// appended relations (a unimodular image of [c * relations | I_n]); when
// that fails, from [c * relations | I_n]; and when that fails too,
// hnf_unit_finish_coefficients.  The finish rows are a basis of the same
// kernel lattice either way.  The zero-row part of the HNF
// transform is an exact kernel basis as well, but it is not reduced (its
// entries can have tens of thousands of bits), so neither the finish nor the
// witness extraction takes its unit rows from it.  Null on failure.
const flint::FmpzMat* hnf_finish_workspace_kernel(
        HnfFinishWorkspace& workspace,
        const ClassGroupContext& context,
        bool finish) noexcept;
// A copy of hnf_finish_workspace_kernel's witness rows.
bool hnf_finish_workspace_witness_coefficients(
        flint::FmpzMat& out,
        HnfFinishWorkspace& workspace,
        const ClassGroupContext& context) noexcept;
// Kernel basis of the relation-dependency (unit) rows: a basis of the left
// kernel {v : v * relations == 0} of the n x g relation matrix.  The LLL route
// reduces [c * relations | I_n] and takes the identity part of the reduced
// rows whose relation part is zero; it is accepted only when exactly
// n - rank such rows exist and every one satisfies v * relations == 0
// (checked by an exact product).  Otherwise the rows rank..n-1 of the HNF
// transform are used, as before the LLL route existed; the transform is
// computed only then.  See "Class groups and order units" in
// docs/reference/algorithms_and_sources.rst.
enum class RelationKernelBasisRoute : unsigned char {
    lll_extended,
    hnf_transform,
    // finish_relation_kernel_basis and saturation_extension_kernel_rows
    // only: the checked rows of FLINT's double-precision LLL phase, without
    // FLINT's final reducedness check.
    lll_double_extended,
};

// Binary exponent of the scale c applied to the relation columns.  It does
// not affect correctness: a too-small c only makes the exact checks fail,
// and the HNF transform rows are then used.  The value is not derived from
// the sufficient bound on c in the cited source.
inline constexpr ulong relation_kernel_lll_scale_bits = 40;

// out = the fmpz_lll-reduced n x (g + n) matrix [c * relations | I_n].
bool lll_relation_kernel_extension(flint::FmpzMat& out,
                                   flint::FmpzMatConstRef relations) noexcept;
// out = the unreduced n x (g + n) matrix [c * relations | I_n], the input of
// lll_relation_kernel_extension and finish_relation_kernel_basis.  Fails
// when `relations` has no rows.
bool relation_kernel_extension_input(flint::FmpzMat& out,
                                     flint::FmpzMatConstRef relations)
        noexcept;
// Applies the two exact checks to a reduced extension and, when both hold,
// sets out to the (n - rank) x n kernel rows in their reduced order.
// Precondition: `rank` is the exact rank of `relations`; the claim that the
// rows are a basis of the full left kernel lattice depends on it.
bool checked_relation_kernel_rows(flint::FmpzMat& out,
                                  flint::FmpzMatConstRef relations,
                                  flint::FmpzMatConstRef reduced_extension,
                                  slong rank) noexcept;
// The fallback: rows rank..n-1 of the FLINT HNF transform of `relations`
// (the rows that map to the zero rows of the HNF).  It computes the
// transform, and fails when the HNF does not have exactly `rank` nonzero
// rows.  For rank == n it returns the 0 x n basis without a transform.
bool hnf_transform_kernel_rows(flint::FmpzMat& out,
                               flint::FmpzMatConstRef relations,
                               slong rank) noexcept;
// The shared selection: the checked rows of `reduced_extension` when it is
// non-null and passes, hnf_transform_kernel_rows otherwise.  Fails only on
// inconsistent shapes or rank.  Precondition: `rank` is the exact rank of
// `relations`.
bool relation_kernel_basis_from_extension(
        flint::FmpzMat& out,
        RelationKernelBasisRoute* route,
        flint::FmpzMatConstRef relations,
        slong rank,
        const flint::FmpzMat* reduced_extension) noexcept;
bool relation_kernel_basis(flint::FmpzMat& out,
                           RelationKernelBasisRoute* route,
                           flint::FmpzMatConstRef relations,
                           slong rank) noexcept;

// A failure that only detail::TestHookAccess (test/test_hook_access.hpp)
// can inject into the double-precision phase of relation_kernel_phase_rows
// (finish_relation_kernel_basis and the finish workspace).  The phase output is zeroed after the phase
// runs, so the fallback is exercised after the phase has changed the
// matrix.  first_phase: the phase status is also read as -1.  kernel_rows:
// the status is kept and the exact checks run on the zeroed matrix, whose
// n rows all have a zero relation part.  The row-count check (n - rank rows)
// fails only when rank >= 1; with rank 0 the n zero rows pass both exact
// checks, so tests must use rank >= 1 (otherwise the workspace would cache
// the zeroed, non-unimodular extension and return zero rows as the basis).
// first_phase_status: only the status is read as -1; the phase output is
// kept, so the status check is the only thing that rejects it.
enum class FinishKernelTestFailure {
    none,
    first_phase,
    kernel_rows,
    first_phase_status
};

// Read by relation_kernel_phase_rows each time its phase runs.  Off by
// default and never set by production code.  Relaxed atomics so a reader
// never races with a test setting them.
class FinishKernelTestSeams {
public:
    static FinishKernelTestFailure failure() noexcept {
        return failure_.load(std::memory_order_relaxed);
    }
    // Counts each phase run that an injected failure replaced.
    static void note_injected() noexcept {
        injected_.fetch_add(1, std::memory_order_relaxed);
    }

private:
    friend class TestHookAccess;
    inline static std::atomic<FinishKernelTestFailure> failure_{
            FinishKernelTestFailure::none};
    inline static std::atomic<slong> injected_{0};
};

// The double-precision phase of relation-kernel reduction, shared by
// finish_relation_kernel_basis and the finish workspace.  For an n x (g + n)
// `extension` that is a unimodular image of [c * relations | I_n] with
// entries of at most FLINT's 250-bit ULLL truncation threshold, it runs the
// first phase of fmpz_lll, fmpz_lll_d_with_removal_knapsack, on `extension`
// in place and sets out to checked_relation_kernel_rows of the result when
// the phase does not return -1 and both exact checks pass.  FLINT's final
// reducedness check (fmpz_lll_is_reduced) is not run; the kernel claim does
// not use it.  False above the threshold (`extension` unchanged) and when
// the phase or a check fails (`extension` changed).  Precondition: `rank`
// is the exact rank of `relations`.
bool relation_kernel_phase_rows(flint::FmpzMat& out,
                                flint::FmpzMat& extension,
                                flint::FmpzMatConstRef relations,
                                slong rank) noexcept;
// The extension route of the relation-saturation kernel.  For rank >= 0
// the exact rank of `relations` (n x g), it sets `rows` to the
// checked_relation_kernel_rows of a reduced [c * relations | I_n] that
// fmpz_mat_is_reduced also certifies with FLINT's default parameters, and
// `extension` to that reduced matrix; `route`, when not null, to
// lll_double_extended for the rows of fmpz_lll's first phase
// (fmpz_lll_d_with_removal_knapsack, entries of at most FLINT's 250-bit
// ULLL truncation threshold) and lll_extended for fmpz_lll's rows.  The
// phase rows are tried first, without FLINT's final reducedness check of
// the whole reduced matrix (fmpz_lll_is_reduced); when the phase is not
// run, returns -1, or its rows fail a check or the certificate, fmpz_lll
// runs on the unchanged input.  So where FLINT's check would accept the
// phase output, the result is fmpz_lll's; otherwise it can be another
// certified basis of the same kernel lattice.  False when fmpz_lll's rows
// also fail.  SaturationKernelTestSeams (relation_saturation_internal.hpp)
// can inject failures.
bool saturation_extension_kernel_rows(flint::FmpzMat& rows,
                                      flint::FmpzMat& extension,
                                      RelationKernelBasisRoute* route,
                                      flint::FmpzMatConstRef relations,
                                      slong rank) noexcept;
// The row-subset form of saturation_extension_kernel_rows, for an n x g
// `relations` matrix A of rank g whose row lattice L(A) has index `order`
// in Z^g, and n > g + extra.  It starts from s = g + extra rows S of A: the
// first g rows in order independent modulo a word-size prime and the first
// `extra` other rows.  It runs saturation_extension_kernel_rows on A_S with
// rank g and pads the results with zeros outside S: `rows` gets the s - g
// kernel rows (relation-kernel vectors of A, LLL-reduced and certified as
// that routine certifies them, spanning the kernel of A_S) and `image` the
// g identity parts of the reduced rows with a nonzero relation part, so
// image * A is a basis of L(A_S).  Kept only when |det(image * A)| equals
// `order`, that is L(A_S) = L(A).  Otherwise the first row of A outside
// L(A_S) is added to S and the attempt repeats, for at most `extra` added
// rows and while S stays smaller than A.  False, with `rows` and `image`
// unchanged, when no such S is found or a check fails; the caller then
// reduces all of A.  SaturationKernelTestSeams can make the index check
// fail (SaturationKernelTestFailure::subset_index).
bool saturation_subset_extension_kernel_rows(
        flint::FmpzMat& rows,
        flint::FmpzMat& image,
        flint::FmpzMatConstRef relations,
        flint::FmpzConstRef order,
        slong extra) noexcept;
// The kernel basis of the HNF unit rows (through
// hnf_unit_witness_coefficients and hnf_unit_finish_coefficients).  It is
// relation_kernel_phase_rows on [c * relations | I_n] when that succeeds,
// and otherwise, for an empty kernel, and for entries above the threshold,
// relation_kernel_basis on the unchanged input.  When FLINT's check would
// accept the phase output, the rows are relation_kernel_basis's rows;
// otherwise they are another basis of the same kernel lattice.
// Precondition: `rank` is the exact rank of `relations`.
bool finish_relation_kernel_basis(flint::FmpzMat& out,
                                  RelationKernelBasisRoute* route,
                                  flint::FmpzMatConstRef relations,
                                  slong rank) noexcept;
// The unit-row coefficients of the HNF unit witnesses:
// finish_relation_kernel_basis of the context's stored relations, after
// checking that fmpz_mat_rank of those relations is the context's relation
// rank.  Without a finish workspace, hnf_unit_log_matrix takes its rows
// from this function for HnfUnitLogKernel::witness, so the unit logs that
// are combined with the unit witnesses use the same rows.  The rows are a
// deterministic function of the stored relations.  With a workspace the
// witness rows can instead be the workspace's finish rows of the same sync
// (hnf_finish_workspace_kernel), another basis of the same kernel lattice.
bool hnf_unit_witness_coefficients(flint::FmpzMat& out,
                                        const ClassGroupContext& context)
        noexcept;
// The unit-row coefficients of the finish's unit logs on the path without a
// finish workspace: the rows of hnf_unit_witness_coefficients.  With a
// finish workspace the finish rows can be another basis of the same kernel
// lattice (hnf_finish_workspace_kernel), and then only the precision the
// finish needs can differ (its pivot choice, residual test and precision
// escalation depend on the basis), never its values or labels.  The rows
// of this function are never composed with witnesses; a workspace's finish
// rows can be, as its witness rows (hnf_finish_workspace_kernel).
bool hnf_unit_finish_coefficients(flint::FmpzMat& out,
                                  const ClassGroupContext& context) noexcept;
bool hnf_unit_witnesses(std::vector<FactoredElement>& out,
                             const ClassGroupContext& context) noexcept;
bool class_relation_witnessed_hnf_basis(
        WitnessedClassRelationHnfBasis& out,
        const ClassGroupContext& context) noexcept;

// Marks covered[j] = 1 for every column j that is the leading (first nonzero)
// column of some row of the module's HNF row basis, and 0 otherwise. One HNF
// row extraction serves every factor base index of a pivot scan.
bool hnf_row_pivot_column_flags(std::vector<char>& covered,
                                fmpz_smat::HnfContext& module,
                                slong ambient_dim) noexcept;

// Whether `relation` is defined over a factor base equal to the context's.
// Local saturation evaluates this once per residue-dlog kernel and fails every
// nondivisible kernel row when it is false.
bool saturation_kernel_relation_base_matches(
        const Relation& relation,
        const ClassGroupContext& context) noexcept;

}  // namespace silex::detail
