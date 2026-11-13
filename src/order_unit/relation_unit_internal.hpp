#pragma once

#include <cstddef>
#include <cstdint>
#include <optional>
#include <vector>

#include <silex/class_group.hpp>
#include <silex/embedding.hpp>
#include <silex/factored_element.hpp>
#include <silex/flint/arb.hpp>
#include <silex/flint/arb_mat.hpp>
#include <silex/flint/fmpz.hpp>
#include <silex/flint/fmpz_mat.hpp>
#include <silex/flint/nmod_mat.hpp>
#include <silex/order_unit.hpp>

#include "../factored_element/factor_screen_hash_internal.hpp"
#include "../lat/certified_lll_internal.hpp"
#include "unit_galois_images_internal.hpp"

namespace silex::detail {

inline constexpr slong kUnitCandidateSortPrecision = 32;
inline constexpr slong kTorsionStartPrecision = 16;
inline constexpr slong kRelAddStartPrecision = 32;
// relation_unit_rank_short (compute.cpp).  The generator logs are read at
// 64 bits: the factor-log bucket the candidate sort requests first (its
// 32-bit target plus exponent and factor-count guard bits rounds up to 64),
// so a cache miss stores the entry the extraction would, and any stored
// entry hits.  A log ball wider than 2^-40, a basis pivot at or below
// 2^-30 in the double elimination, or a valuation above 2^52 makes the
// precheck inconclusive.  The kernel pivot threshold is the reference's
// (buch2.c:2969, compute_multiple_of_R_pivot: binary exponent above -32,
// so |x| >= 2^-31).
inline constexpr slong kUnitRankPrecheckLogPrecision = 64;
inline constexpr slong kUnitRankPrecheckLogRadiusExp = -40;
inline constexpr double kUnitRankPrecheckBasisPivotMin =
        9.3132257461547852e-10;  // 2^-30
inline constexpr double kUnitRankPrecheckPivotMin =
        4.6566128730773926e-10;  // 2^-31
// The class/unit loop runs the precheck on fields of degree 4 and up only.
inline constexpr slong kUnitRankPrecheckMinDegree = 4;
// Resource cap on the precision doubling of dependent-unit recovery; it is
// not a mathematical bound.  Coordinate radii below 2^-127 suffice to
// reconstruct a denominator below 2^63 (1 / (2 B^2) > 2^-127 for B < 2^63;
// see docs/reference/algorithms_and_sources.rst), so the cap leaves ample
// room for the log-embedding loss of large compact exponents.  Reaching it
// fails the search, and add_dependent_unit then leaves the group unchanged.
inline constexpr slong kRelAddMaxPrecision = WORD(1) << 16;
inline constexpr slong kReduceModUnitsMaxPrecision = 10000;
// Termination bound of reduce_relation_units_modulo, not a mathematical
// bound: the most approximate reductions it applies at one precision before
// it doubles the precision as the reference does after every approximate
// rounding.  The reference (Clgp/Map.jl:reduce_mod_units, v0.38.6, line 614)
// declares cnt = 10 but never reads it; the same count is used here.
inline constexpr slong kReduceModUnitsApproximateRetries = 10;

enum class RelationTorsionStatus {
    torsion,
    non_torsion,
    inconclusive
};

struct RelationUnitCandidateBatchState {
    std::vector<slong> relations_used;
    slong extra_relation_count = 0;
    ulong random_state = UWORD(0x9e3779b97f4a7c15);
    // Dixon setup of the last transposed relation basis solved by
    // unit_candidate_witnesses: the basis, the prime FLINT's
    // fmpz_mat_find_good_prime_and_invert would choose for it (0 when
    // nothing is cached), and the LU factorization of the basis modulo that
    // prime as nmod_mat_lu leaves it: P * basis = L * U with L unit lower
    // and U upper triangular, both packed in dixon_lu, and row i of
    // P * basis equal to row dixon_perm[i] of the basis.  A call whose basis
    // equals the cached one reuses them; any other basis replaces the entry.
    flint::FmpzMat dixon_basis{0, 0};
    flint::NmodMat dixon_lu{0, 0, 2};
    std::vector<slong> dixon_perm;
    ulong dixon_prime = 0;
};

struct ReduceUnitsInverseCacheEntry {
    slong precision = 0;
    slong rank = 0;
    flint::ArbMat inverse;

    ReduceUnitsInverseCacheEntry(slong p, slong r) noexcept
        : precision(p),
          rank(r),
          inverse(r, r) {
    }

    ReduceUnitsInverseCacheEntry(
            ReduceUnitsInverseCacheEntry&&) noexcept = default;
    ReduceUnitsInverseCacheEntry& operator=(
            ReduceUnitsInverseCacheEntry&&) noexcept = default;

    ReduceUnitsInverseCacheEntry(
            const ReduceUnitsInverseCacheEntry&) = delete;
    ReduceUnitsInverseCacheEntry& operator=(
            const ReduceUnitsInverseCacheEntry&) = delete;
};

struct FactoredLogMemoValue {
    LogEmbeddingMode mode = LogEmbeddingMode::plain;
    slong precision = 0;
    std::uint64_t cache_version = 0;
    flint::ArbVec logs;

    explicit FactoredLogMemoValue(slong places) noexcept
        : logs(places) {
    }

    FactoredLogMemoValue(FactoredLogMemoValue&&) noexcept = default;
    FactoredLogMemoValue& operator=(FactoredLogMemoValue&&) noexcept =
            default;

    FactoredLogMemoValue(const FactoredLogMemoValue&) = delete;
    FactoredLogMemoValue& operator=(const FactoredLogMemoValue&) = delete;
};

// A memoized candidate, stored compactly: factor i is
// FactoredLogMemo::factors[factor_indices[i]] with exponent exponents[i].
struct FactoredLogMemoEntry {
    std::uint64_t fingerprint = 0;
    std::vector<std::size_t> factor_indices;
    std::vector<slong> exponents;
    std::vector<FactoredLogMemoValue> results;
};

// Logarithmic embeddings of relation-unit candidates, kept across the
// candidate batches and validation rounds of one extraction.  The same
// candidate (the same factors and exponents, in the same order) is embedded
// again by the reduction, the sort, and the torsion test, and again when a
// later round rebuilds it from the same relations.  Candidates repeat a few
// distinct factors many times, so each distinct factor is stored once.
//
// An exact hit (same mode and precision) returns exactly the value
// FactoredElement::logarithmic_embedding would compute again.  A miss with a
// stored result of the same mode at a higher precision returns that result
// rounded to the requested precision: an enclosure of the same vector,
// usually tighter than a fresh call's (see memoized_factored_log_embedding).
// A result is stored only when the embedding cache's
// version did not change during the call, and returned only while the
// version is still the same.  The version changes when a cached factor log
// is upgraded, when a store fails, and when a factor log missed the cache
// and then failed (a factor that fails at one precision and is stored at a
// doubled one would otherwise make a fresh call finish earlier, at a
// different rounding).  So in a stored call every factor log either hit the
// cache or was computed and stored once at the precision it was asked for,
// and a fresh call reads each one back from the cache at the same
// precisions: the sum, its precision loop, and the side effects on the
// context (none: no factor is recomputed) are unchanged.
struct FactoredLogMemo {
    std::vector<Element> factors;
    // factor_screen_hash of each factor.
    std::vector<std::uint64_t> factor_hashes;
    // The FactoredElementAccess origin of the factored-element factor each
    // factor was copied from, or 0 when it was stored from a bare Element.
    std::vector<std::uint64_t> factor_origins;
    // Open-addressing table over `factors`: a power-of-two number of slots,
    // each a factor index or empty (SIZE_MAX), probed linearly from the
    // factor's hash; kept at most half full.
    std::vector<std::size_t> factor_table;
    std::vector<FactoredLogMemoEntry> entries;
    // Element::equal results between factors of different origins: a
    // candidate against a stored entry's factors, and the candidate's own
    // factors when a miss merges them.  The same few pairs of origins recur
    // across the candidates of one extraction.
    FactorOriginPairCache origin_pairs;
    slong hits = 0;
    slong stores = 0;
};

// Sets `index` to the position of `element` in memo.factors, appending a
// copy when no stored factor equals it (Element::equal, which also requires
// the same parent).  Fails when `element` is undefined or has no parent,
// when copying it fails, or when growing the hash table would overflow; on
// failure memo.factors, memo.factor_hashes and memo.factor_origins are not
// modified.
bool factored_log_memo_factor_index(std::size_t& index,
                                    FactoredLogMemo& memo,
                                    const Element& element) noexcept;

// The same, for factor `position` of `value` (below value.length()): its
// cached screen hash routes the search, and a stored factor with its
// nonzero origin is equal to it without a comparison.
bool factored_log_memo_factor_index(std::size_t& index,
                                    FactoredLogMemo& memo,
                                    const FactoredElement& value,
                                    std::size_t position) noexcept;

// FactoredElement::logarithmic_embedding through `memo` (a direct call when
// `memo` is null).  Same arguments, result, and failure as the direct call.
bool memoized_factored_log_embedding(
        flint::ArbVecRef out,
        FactoredLogMemo* memo,
        const FactoredElement& value,
        EmbeddingContext& embeddings,
        LogEmbeddingMode mode,
        slong precision,
        const DiagnosticsContext* diagnostics = nullptr) noexcept;

struct RelationUnitExtractionState {
    slong torsion_precision = kTorsionStartPrecision;
    slong rel_add_precision = kRelAddStartPrecision;
    slong cutoff_inverse_precision = 0;
    slong cutoff_inverse_rank = 0;
    std::optional<flint::ArbMat> cutoff_inverse;
    std::vector<ReduceUnitsInverseCacheEntry>
            reduce_mod_units_inverses;
    std::vector<FactoredElement> reduce_mod_units_log_generators;
    RelationUnitCandidateBatchState unit_candidate_batch;
    FactoredLogMemo factored_log_memo;
    flint::Fmpz validation_index_bound;
    flint::Arb expected_regulator;
    bool has_expected_regulator = false;
    bool saturation_at_two_done = false;
    bool expand_reduce_mod_units_log_generators = false;
    bool reduce_mod_units_log_generator_expansion_attempted = false;
    bool reduce_mod_units_log_generators_expanded = false;
    // Units known before any relation search, added to the unit context
    // ahead of the relation-kernel candidates by set_class_relation_units
    // and counted toward the kernel-unit need.  A grh request on a field
    // defined by Phi_m sets them to the cyclotomic units
    // (detail::cyclotomic_field_units, after source add_cyclotomic_units),
    // and one on a field defined by psi_n to rank independent real
    // cyclotomic units (detail::real_cyclotomic_field_units); empty
    // otherwise.
    std::vector<FactoredElement> seed_units;
    // The automorphism of a cyclic cubic field whose images the unit search
    // adds after each unit it accepts (unit_galois_images_internal.hpp),
    // prepared on first use.
    UnitGaloisImageState unit_galois_images;

    const Element* expanded_reduce_mod_units_log_generator(
            slong index,
            slong rank) const noexcept {
        if (!reduce_mod_units_log_generators_expanded || index < 0 ||
            rank <= 0 ||
            reduce_mod_units_log_generators.size() !=
                    static_cast<std::size_t>(rank) ||
            index >= rank) {
            return nullptr;
        }

        const FactoredElement& generator =
                reduce_mod_units_log_generators[
                        static_cast<std::size_t>(index)];
        slong exponent = 0;
        const Element* factor = generator.factor(0);
        if (generator.length() != 1 || factor == nullptr ||
            !generator.exponent(exponent, 0) || exponent != 1) {
            return nullptr;
        }
        return factor;
    }

    void clear_dependent_unit_cache() noexcept {
        cutoff_inverse.reset();
        cutoff_inverse_precision = 0;
        cutoff_inverse_rank = 0;
        reduce_mod_units_inverses.clear();
        reduce_mod_units_log_generators.clear();
        reduce_mod_units_log_generator_expansion_attempted = false;
        reduce_mod_units_log_generators_expanded = false;
    }
};

bool conj_log_cutoff_inverse(const flint::ArbMat*& out,
                             RelationUnitExtractionState& extraction_state,
                             const OrderUnitGroup& group,
                             EmbeddingContext& embeddings,
                             slong& precision) noexcept;

bool unit_candidate_torsion_status(
        RelationTorsionStatus& status,
        RelationUnitExtractionState& extraction_state,
        const FactoredElement& candidate,
        EmbeddingContext& embeddings) noexcept;
bool add_dependent_unit(bool& changed,
                              OrderUnitGroup& group,
                              const FactoredElement& candidate,
                              EmbeddingContext& embeddings,
                              RelationUnitExtractionState& extraction_state,
                              slong precision) noexcept;
// LLL-reduces the stored units of `group` (see compute.cpp).  A non-null
// `memo` is passed to the log embeddings of the reduction and of set_units;
// it does not change the result.
bool reduce_stored_relation_units(bool& changed,
                               OrderUnitGroup& group,
                               EmbeddingContext& embeddings,
                               slong precision,
                               FactoredLogMemo* memo = nullptr) noexcept;
// FLINT fallback of the stored-unit LLL: sets `reduced` and `transform`
// (sized like `scaled` and square) to what fmpz_lll(scaled, identity)
// returns in FLINT's default context, through the shared certified first
// phase (lat::detail::certified_fmpz_lll), and returns its route.
lat::detail::CertifiedLllRoute reduce_unit_log_rows_with_flint(
        flint::FmpzMat& reduced,
        flint::FmpzMat& transform,
        const flint::FmpzMat& scaled,
        const DiagnosticsContext* diagnostics) noexcept;
// Sets units[i] to prod_j units[j]^transform[i, j] with word-size factored
// exponents.  Fails, leaving units unchanged, when an exponent overflows or
// the inputs are invalid; `overflowed` is true only in the first case.
bool transform_factored_units(std::vector<FactoredElement>& units,
                              const flint::FmpzMat& transform,
                              bool& overflowed) noexcept;
// The same transform with exponents of any size (reference `_transform`,
// FactoredElem.jl:339-365), used when transform_factored_units overflows.
// When the merged exponents fit in slong, units gets those products and
// has_wide is false.  Otherwise units gets equal word-size units rebuilt by
// the bounded compact reconstruction (reference vec_chinese_units), wide gets
// the transformed products, and has_wide is true.  `order` must be the
// maximal order and the units a full-rank system of its units.  With
// rebuild_fitting, merged products that fit in slong are rebuilt the same
// way (has_wide false), falling back to the merged products if the rebuild
// fails; reduce_stored_units_vector sets it past its factor-count cutoff.
bool transform_factored_units_wide(std::vector<FactoredElement>& units,
                                   WideFactoredUnits& wide, bool& has_wide,
                                   const flint::FmpzMat& transform,
                                   const Order& order,
                                   EmbeddingContext& embeddings,
                                   const DiagnosticsContext* diagnostics,
                                   bool rebuild_fitting = false) noexcept;
// True when the reduce-mod-units precision ladder should stop on the
// coordinate matrix `rows`: some entry is a ball of radius at most 0.1 that
// contains a half-integer, and every entry that defeats the approximate
// rounding at `precision` is a ball of radius at most 0.1.
bool coordinate_rows_stop_at_half_integer_tie(const flint::ArbMat& rows,
                                              slong precision) noexcept;
bool reduce_relation_units_modulo(std::vector<FactoredElement>& values,
                            const OrderUnitGroup& group,
                            EmbeddingContext& embeddings,
                            slong start_precision,
                            RelationUnitExtractionState* extraction_state =
                                    nullptr) noexcept;

}  // namespace silex::detail
