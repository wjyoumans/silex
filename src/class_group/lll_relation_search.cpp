#include <silex/class_group.hpp>
#include <silex/flint/fmpq_poly.hpp>
#include <silex/ideal.hpp>
#include <silex/ideal_factorization.hpp>
#include <silex/order_element.hpp>
#include <silex/signature.hpp>
#include <silex/unit.hpp>

#include "class_group_certification_internal.hpp"
#include "class_group_internal.hpp"
#include "lll_relation_search_internal.hpp"
#include "relation_candidate_internal.hpp"
#include "relation_search_internal.hpp"
#include "../ideal/ideal_access_internal.hpp"
#include "../ideal/prime_inverse_internal.hpp"
#include "../order/order_internal.hpp"
#include "../order_unit/class_unit_transaction_internal.hpp"

#include <flint/fmpq_poly.h>
#include <flint/fmpq_mat.h>
#include <flint/fmpz.h>
#include <flint/fmpz_mat.h>
#include <flint/ulong_extras.h>

#include <algorithm>
#include <numeric>
#include <unordered_map>
#include <utility>
#include <vector>

namespace silex {
namespace detail::relation_search {

constexpr slong kSmallLllInitialPrecision = 200;
constexpr ulong kLllRoutePhase = UWORD(8);

// Smallest field degree at which one random-walk ideal R serves every pivot
// of a pass (see collect_pivot_lll_ideal).  Below it each pivot draws its
// own R, as before.  It is the shared large-field crossover, which also
// starts the cyclotomic Galois-image step.
constexpr slong kPassRandomIdealMinDegree =
        detail::kLargeFieldRelationSearchMinDegree;

bool small_lll_selection_bound(flint::Fmpz& out,
                                     const Ideal& ideal,
                                     const Order& order,
                                     const IdealLatticeLllData& context)
        noexcept {
    const slong degree = order.degree();
    if (degree <= 0 ||
        flint::fmpz_sgn(flint::FmpzConstRef(context.gram_denominator)) <= 0) {
        return false;
    }

    flint::Fmpz discriminant;
    flint::Fmpz ideal_norm;
    flint::Fmpz product;
    if (!order.discriminant(flint::FmpzRef(discriminant)) ||
        !ideal.norm(flint::FmpzRef(ideal_norm)) ||
        flint::fmpz_sgn(flint::FmpzConstRef(ideal_norm)) <= 0) {
        return false;
    }

    flint::fmpz_abs(flint::FmpzRef(discriminant),
                    flint::FmpzConstRef(discriminant));
    flint::fmpz_mul(flint::FmpzRef(product),
                    flint::FmpzConstRef(ideal_norm),
                    flint::FmpzConstRef(ideal_norm));
    flint::fmpz_mul(flint::FmpzRef(product), flint::FmpzConstRef(product),
                    flint::FmpzConstRef(discriminant));
    fmpz_root(out.raw(), product.raw(), static_cast<ulong>(degree));
    flint::fmpz_mul(flint::FmpzRef(out), flint::FmpzConstRef(out),
                    flint::FmpzConstRef(context.gram_denominator));
    return flint::fmpz_sgn(flint::FmpzConstRef(out)) > 0;
}

bool select_small_lll_rows(
        std::vector<slong>& selected,
        const IdealLatticeLllData& context,
        const Ideal& ideal,
        const Order& order) noexcept {
    selected.clear();
    const slong degree = order.degree();
    if (degree <= 0 ||
        flint::fmpz_mat_nrows(context.scaled_gram) != degree ||
        flint::fmpz_mat_ncols(context.scaled_gram) != degree) {
        return false;
    }

    slong target = degree / 4;
    if (target < 2) {
        target = degree;
    }
    if (target <= 0 || target > degree) {
        return false;
    }

    flint::Fmpz bound;
    if (!small_lll_selection_bound(bound, ideal, order, context)) {
        return false;
    }

    auto select_with_bound = [&]() noexcept {
        selected.clear();
        for (slong row = 0; row < degree; ++row) {
            if (flint::fmpz_cmp(
                        flint::fmpz_mat_entry(
                                flint::FmpzMatConstRef(context.scaled_gram),
                                row, row),
                        flint::FmpzConstRef(bound)) < 0) {
                selected.push_back(row);
            }
        }
    };

    select_with_bound();
    while (static_cast<slong>(selected.size()) < target) {
        flint::fmpz_mul_2exp(flint::FmpzRef(bound),
                             flint::FmpzConstRef(bound), UWORD(1));
        select_with_bound();
    }
    return true;
}

bool set_small_lll_combination(flint::FmpzMat& out,
                                     flint::FmpzMatConstRef basis,
                                     slong left_row,
                                     slong right_row,
                                     slong sign) noexcept {
    const slong columns = flint::fmpz_mat_ncols(basis);
    if (flint::fmpz_mat_nrows(out) != 1 ||
        flint::fmpz_mat_ncols(out) != columns ||
        left_row < 0 || left_row >= flint::fmpz_mat_nrows(basis) ||
        right_row < 0 || right_row >= flint::fmpz_mat_nrows(basis) ||
        (sign != 1 && sign != -1)) {
        return false;
    }

    for (slong column = 0; column < columns; ++column) {
        flint::FmpzRef entry = flint::fmpz_mat_entry(out, 0, column);
        flint::fmpz_set(entry, flint::fmpz_mat_entry(basis, left_row, column));
        if (sign > 0) {
            flint::fmpz_add(entry, flint::FmpzConstRef(entry.raw()),
                            flint::fmpz_mat_entry(basis, right_row, column));
        } else {
            flint::fmpz_sub(entry, flint::FmpzConstRef(entry.raw()),
                            flint::fmpz_mat_entry(basis, right_row, column));
        }
    }
    return true;
}

namespace {

// The basis rows of candidate number index (0-based) in the reference
// small-LLL order: the selected rows first, then the sums and then the
// differences of pairs.  right_row < 0 marks a single row.
bool small_lll_candidate_rows(slong& left_row,
                              slong& right_row,
                              slong& sign,
                              slong index,
                              const std::vector<slong>& selected) noexcept {
    const slong selected_count = static_cast<slong>(selected.size());
    if (selected_count <= 0 || index < 0) {
        return false;
    }

    if (index < selected_count) {
        left_row = selected[static_cast<std::size_t>(index)];
        right_row = -1;
        sign = 0;
        return true;
    }

    if (index > selected_count * selected_count) {
        return false;
    }

    slong c = index - selected_count;
    sign = 1;
    if (c > selected_count * (selected_count - 1) / 2) {
        c -= selected_count * (selected_count - 1) / 2;
        sign = -1;
    }

    slong left = 1;
    while (c + left - 1 >= selected_count) {
        c -= selected_count - left;
        ++left;
    }
    const slong right = c + left - 1;
    if (left < 1 || left > selected_count ||
        right < 0 || right >= selected_count) {
        return false;
    }
    left_row = selected[static_cast<std::size_t>(left - 1)];
    right_row = selected[static_cast<std::size_t>(right)];
    return true;
}

}  // namespace

bool set_small_lll_next_candidate(
        flint::FmpzMat& out,
        slong& count_after_next,
        const IdealLatticeLllData& context,
        const std::vector<slong>& selected) noexcept {
    slong left_row = -1;
    slong right_row = -1;
    slong sign = 0;
    if (!small_lll_candidate_rows(left_row, right_row, sign,
                                  count_after_next, selected)) {
        return false;
    }

    if (right_row < 0) {
        if (!copy_ideal_basis_row_coordinates(
                    out, flint::FmpzMatConstRef(context.basis), left_row)) {
            return false;
        }
    } else if (!set_small_lll_combination(
                       out, flint::FmpzMatConstRef(context.basis), left_row,
                       right_row, sign)) {
        return false;
    }
    ++count_after_next;
    return true;
}

namespace {

constexpr ulong kSmallLllOrbitKeyPrime = UWORD(2147483647);

ulong small_lll_orbit_key(const ulong* key_row,
                          const fmpz_mat_t coordinates,
                          slong degree) noexcept {
    ulong key = 0;
    for (slong j = 0; j < degree; ++j) {
        const ulong value = fmpz_fdiv_ui(
                fmpz_mat_entry(coordinates, 0, j), kSmallLllOrbitKeyPrime);
        key = (key + value * key_row[j]) % kSmallLllOrbitKeyPrime;
    }
    return key;
}

// Per-ideal record of candidates whose generator relation factored over
// the base: their coordinates and exponent row.
struct SmallLllOrbitEntry {
    flint::FmpzMat coordinates{0, 0};
    flint::FmpzMat row{0, 0};
};

struct SmallLllOrbitState {
    std::vector<SmallLllOrbitEntry> entries;
    // key of an image u * Z^k -> (entry index, k).
    std::unordered_multimap<ulong, std::pair<slong, slong>> image_keys;
    flint::FmpzMat image{0, 0};
    flint::Fmpz scaled;
};

// True (`skip` set) only when `coordinates` is exactly u * Z^k for a
// recorded entry u whose exponent row is, at this moment, a stored relation
// row.  The full candidate test would then (relation_candidate.cpp
// try_coordinate_candidate_den and class_group.cpp try_append_*_generator_
// relation_ / append_relation_with_outcome_) pass the norm prefilter, count
// the candidate, factor zeta^k * alpha to the same row, and under the
// keep_nonduplicate policy count one skipped dependent relation and change
// nothing else.  The caller applies exactly those effects.
void try_small_lll_orbit_skip(bool& skip,
                              const ClassGroupContext& context,
                              const SmallLllTorsionOrbit& orbit,
                              SmallLllOrbitState& state,
                              const flint::FmpzMat& coordinates) noexcept {
    skip = false;
    if (state.entries.empty() ||
        !ClassGroupRelationSearchAccess::
                generator_relation_policy_keeps_nonduplicate(context)) {
        return;
    }
    const slong n = orbit.degree;
    const ulong key = small_lll_orbit_key(orbit.key_rows.data(),
                                          coordinates.raw(), n);
    const auto range = state.image_keys.equal_range(key);
    for (auto it = range.first; it != range.second; ++it) {
        const SmallLllOrbitEntry& entry =
                state.entries[static_cast<std::size_t>(it->second.first)];
        const std::size_t power = static_cast<std::size_t>(it->second.second);
        fmpz_mat_mul(state.image.raw(), entry.coordinates.raw(),
                     orbit.numerators[power - 1].raw());
        const fmpz* den = orbit.denominators[power - 1].raw();
        bool equal = true;
        for (slong j = 0; j < n && equal; ++j) {
            const fmpz* value = fmpz_mat_entry(coordinates.raw(), 0, j);
            if (fmpz_is_one(den)) {
                equal = fmpz_equal(value,
                                   fmpz_mat_entry(state.image.raw(), 0, j));
            } else {
                fmpz_mul(state.scaled.raw(), value, den);
                equal = fmpz_equal(state.scaled.raw(),
                                   fmpz_mat_entry(state.image.raw(), 0, j));
            }
        }
        if (!equal) {
            continue;
        }
        bool contains = false;
        if (ClassGroupRelationSearchAccess::relations_contain_row(
                    contains, context, flint::FmpzMatConstRef(entry.row)) &&
            contains) {
            skip = true;
        }
        return;
    }
}

void record_small_lll_orbit_entry(SmallLllOrbitState& state,
                                  const SmallLllTorsionOrbit& orbit,
                                  const flint::FmpzMat& coordinates,
                                  flint::FmpzMat& row) noexcept {
    const slong n = orbit.degree;
    const slong index = static_cast<slong>(state.entries.size());
    SmallLllOrbitEntry entry;
    entry.coordinates = flint::FmpzMat(1, n);
    fmpz_mat_set(entry.coordinates.raw(), coordinates.raw());
    entry.row = flint::FmpzMat(1, fmpz_mat_ncols(row.raw()));
    entry.row.swap(row);
    for (slong k = 1; k < orbit.torsion_order; ++k) {
        state.image_keys.emplace(
                small_lll_orbit_key(
                        orbit.key_rows.data() +
                                static_cast<std::size_t>(k * n),
                        coordinates.raw(), n),
                std::pair<slong, slong>(index, k));
    }
    state.entries.push_back(std::move(entry));
}

}  // namespace

void build_small_lll_torsion_orbit(SmallLllTorsionOrbit& out,
                                   const Order& order,
                                   const NormPrefilter* norm_prefilter)
        noexcept {
    out.active = false;
    out.skipped_candidates = 0;
    out.numerators.clear();
    out.denominators.clear();
    out.key_rows.clear();
    const NumberField* field = order.parent();
    const slong n = order.degree();
    if (field == nullptr || n <= 0) {
        return;
    }
    // The coordinate-norm prefilter reads coordinates as power-basis
    // coefficients; keep the orbit off unless that reading is the order's.
    if (norm_prefilter != nullptr && norm_prefilter->valid &&
        norm_prefilter->has_equation_order_norm_polynomial &&
        !order.is_equation_order()) {
        return;
    }
    if (n % 2 != 0 || !is_totally_complex(*field)) {
        return;
    }
    flint::Fmpz w;
    Element zeta(*field);
    if (!zeta.is_defined() ||
        !roots_of_unity(flint::FmpzRef(w), zeta, *field) ||
        fmpz_cmp_ui(w.raw(), 2) <= 0 || !fmpz_fits_si(w.raw())) {
        return;
    }
    const slong torsion_order = fmpz_get_si(w.raw());

    flint::FmpqMat z(n, n);
    flint::FmpzMat unit_row(1, n);
    flint::FmpqMat image_row(1, n);
    OrderElement basis_element(order);
    Element basis_value(*field);
    Element product(*field);
    if (!basis_element.is_defined() || !basis_value.is_defined() ||
        !product.is_defined()) {
        return;
    }
    for (slong j = 0; j < n; ++j) {
        fmpz_mat_zero(unit_row.raw());
        fmpz_one(fmpz_mat_entry(unit_row.raw(), 0, j));
        if (!basis_element.set_coordinates(
                    flint::FmpzMatConstRef(unit_row)) ||
            !basis_element.get_element(basis_value) ||
            !product.multiply(zeta, basis_value) ||
            !order.coordinates(flint::FmpqMatRef(image_row), product)) {
            return;
        }
        for (slong i = 0; i < n; ++i) {
            fmpq_set(fmpq_mat_entry(z.raw(), j, i),
                     fmpq_mat_entry(image_row.raw(), 0, i));
        }
    }

    flint::FmpzMat z_num(n, n);
    flint::Fmpz z_den;
    fmpq_mat_get_fmpz_mat_matwise(z_num.raw(), z_den.raw(), z.raw());
    out.numerators.reserve(static_cast<std::size_t>(torsion_order - 1));
    out.denominators.reserve(static_cast<std::size_t>(torsion_order - 1));
    for (slong k = 1; k < torsion_order; ++k) {
        flint::FmpzMat numerator(n, n);
        flint::Fmpz denominator;
        if (k == 1) {
            fmpz_mat_set(numerator.raw(), z_num.raw());
            fmpz_set(denominator.raw(), z_den.raw());
        } else {
            fmpz_mat_mul(numerator.raw(), out.numerators.back().raw(),
                         z_num.raw());
            fmpz_mul(denominator.raw(), out.denominators.back().raw(),
                     z_den.raw());
        }
        out.numerators.push_back(std::move(numerator));
        out.denominators.push_back(std::move(denominator));
    }

    // key vector c and its images Z^k c / d_k mod p.
    out.key_rows.assign(static_cast<std::size_t>(torsion_order * n), 0);
    for (slong j = 0; j < n; ++j) {
        out.key_rows[static_cast<std::size_t>(j)] =
                UWORD(1) + (static_cast<ulong>(j + 1) * UWORD(2654435761)) %
                                   (kSmallLllOrbitKeyPrime - 1);
    }
    for (slong k = 1; k < torsion_order; ++k) {
        const fmpz_mat_struct* numerator =
                out.numerators[static_cast<std::size_t>(k - 1)].raw();
        const ulong den = fmpz_fdiv_ui(
                out.denominators[static_cast<std::size_t>(k - 1)].raw(),
                kSmallLllOrbitKeyPrime);
        if (den == 0) {
            out.key_rows.clear();
            return;
        }
        const ulong den_inverse = n_invmod(den, kSmallLllOrbitKeyPrime);
        for (slong j = 0; j < n; ++j) {
            ulong value = 0;
            for (slong i = 0; i < n; ++i) {
                const ulong entry = fmpz_fdiv_ui(
                        fmpz_mat_entry(numerator, j, i),
                        kSmallLllOrbitKeyPrime);
                value = (value + entry * out.key_rows[
                                 static_cast<std::size_t>(i)]) %
                        kSmallLllOrbitKeyPrime;
            }
            out.key_rows[static_cast<std::size_t>(k * n + j)] =
                    (value * den_inverse) % kSmallLllOrbitKeyPrime;
        }
    }
    out.degree = n;
    out.torsion_order = torsion_order;
    out.active = true;
}

slong small_lll_initial_embedding_precision(slong degree) noexcept {
    return ideal_lattice_initial_embedding_precision(kSmallLllInitialPrecision,
                                                     degree);
}

bool collect_order_small_lll_relations(
        ClassGroupContext& context,
        const Order& order,
        const Ideal& order_ideal,
        NormPrefilter* norm_prefilter,
        slong target_relation_kernel_units,
        const detail::ClassGroupRelationOptions& options,
        slong& candidates_tried,
        slong& accepted_relations,
        bool& goal_reached,
        bool& partial_throttle_exit,
        ClassGroupRelationSource source,
        slong max_good_relations,
        IdealLatticeRoundedEmbeddingCache* lll_cache,
        SmallLllTorsionOrbit* torsion_orbit) noexcept {
    const DiagnosticsContext* diagnostics = context.diagnostics();
    SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::class_group,
                        "class_group.small_lll.collect_order");
    if (goal_reached || partial_throttle_exit ||
        candidates_tried >= options.max_candidates ||
        accepted_relations >= options.max_relations) {
        return true;
    }

    IdealLatticeLllData t2_context;
    {
        SILEX_PROFILE_SCOPE(
                diagnostics, DiagnosticsModule::class_group,
                "class_group.small_lll.build_t2_context");
        IdealLatticeRoundedEmbeddingCache local_lll_cache;
        if (!build_ideal_lattice_rounded_embedding_lll_data(
                    t2_context, order_ideal, kSmallLllInitialPrecision,
                    lll_cache != nullptr ? *lll_cache : local_lll_cache,
                    diagnostics)) {
            return false;
        }
    }

    std::vector<slong> selected;
    {
        SILEX_PROFILE_SCOPE(
                diagnostics, DiagnosticsModule::class_group,
                "class_group.small_lll.select_rows");
        if (!select_small_lll_rows(selected, t2_context, order_ideal,
                                         order)) {
            return false;
        }
    }


    flint::FmpzMat coordinates(1, order.degree());
    const bool use_orbit = torsion_orbit != nullptr && torsion_orbit->active &&
            torsion_orbit->degree == order.degree();
    SmallLllOrbitState orbit_state;
    flint::FmpzMat captured_row(use_orbit ? 1 : 0,
                                use_orbit ? context.generator_count() : 0);
    if (use_orbit) {
        orbit_state.image = flint::FmpzMat(1, order.degree());
    }
    slong count = 0;
    slong good_relations = 0;
    const slong processed_limit =
            static_cast<slong>(selected.size() * selected.size());
    // The candidates are rows and sums or differences of two rows of
    // t2_context.basis, so the split-prime norm evaluation can reuse
    // per-row values (SplitPrimeResultant::bind_row_basis).  The binding
    // ends with this ideal's loop, before t2_context goes away.
    SplitPrimeResultant* split_prime_resultant =
            norm_prefilter != nullptr
                    ? &norm_prefilter->split_prime_resultant
                    : nullptr;
    struct RowBasisBinding {
        SplitPrimeResultant* evaluator;
        RowBasisBinding(SplitPrimeResultant* bound,
                        const fmpz_mat_struct* basis) noexcept
            : evaluator(bound) {
            if (evaluator != nullptr) {
                evaluator->bind_row_basis(basis);
            }
        }
        RowBasisBinding(const RowBasisBinding&) = delete;
        RowBasisBinding& operator=(const RowBasisBinding&) = delete;
        ~RowBasisBinding() {
            if (evaluator != nullptr) {
                evaluator->bind_row_basis(nullptr);
            }
        }
    };
    const RowBasisBinding row_basis_binding(split_prime_resultant,
                                            t2_context.basis.raw());
    SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::class_group,
                        "class_group.small_lll.candidate_loop");
    while (set_small_lll_next_candidate(coordinates, count,
                                              t2_context, selected)) {
        // reference single_env checks I.cnt > length(I.b)^2 after fetching the
        // next candidate; mirror that boundary before exact relation testing.
        if (count > processed_limit) {
            break;
        }
        const slong relation_count_before = context.relation_count();
        bool orbit_skip = false;
        // try_coordinate_candidate returns at once on either budget; leave
        // that case to it.
        if (use_orbit && candidates_tried < options.max_candidates &&
            accepted_relations < options.max_relations) {
            try_small_lll_orbit_skip(orbit_skip, context, *torsion_orbit,
                                     orbit_state, coordinates);
        }
        if (orbit_skip) {
            // The full test's only effects for this candidate: it is
            // counted, and its row is a duplicate of a stored row.
            ++candidates_tried;
            ++torsion_orbit->skipped_candidates;
            SILEX_PROFILE_EVENT(diagnostics, DiagnosticsModule::class_group,
                                "class_group.candidate_relation");
            ClassGroupRelationSearchAccess::record_skipped_dependent(context);
            SILEX_LOG(diagnostics, DiagnosticsModule::class_group,
                      LogLevel::detail, "skipped duplicate relation");
        } else {
            SILEX_PROFILE_SCOPE(
                    diagnostics, DiagnosticsModule::class_group,
                    "class_group.small_lll.candidate_try");
            if (use_orbit) {
                ClassGroupRelationSearchAccess::
                        arm_generator_relation_row_capture(context,
                                                           &captured_row);
            }
            slong left_row = -1;
            slong right_row = -1;
            slong sign = 0;
            if (split_prime_resultant != nullptr &&
                small_lll_candidate_rows(left_row, right_row, sign,
                                         count - 1, selected)) {
                split_prime_resultant->set_row_combination(left_row,
                                                           right_row, sign);
            }
            const bool tried = try_coordinate_candidate(
                    context, order, coordinates, norm_prefilter,
                    source,
                    target_relation_kernel_units,
                    options.max_candidates, options.max_relations,
                    candidates_tried, accepted_relations,
                    options.requested_certification, goal_reached,
                    partial_throttle_exit);
            if (split_prime_resultant != nullptr) {
                split_prime_resultant->clear_row_combination();
            }
            const bool captured =
                    use_orbit &&
                    ClassGroupRelationSearchAccess::
                            disarm_generator_relation_row_capture(context);
            if (!tried) {
                return false;
            }
            if (captured) {
                record_small_lll_orbit_entry(orbit_state, *torsion_orbit,
                                             coordinates, captured_row);
            }
        }
        if (context.relation_count() > relation_count_before) {
            good_relations += context.relation_count() - relation_count_before;
            if (max_good_relations > -1 &&
                max_good_relations < good_relations) {
                break;
            }
        }
        if (goal_reached || partial_throttle_exit ||
            candidates_tried >= options.max_candidates ||
            accepted_relations >= options.max_relations) {
            break;
        }
    }

    return true;
}

ulong random_next(ulong& state) noexcept {
    state = state * UWORD(6364136223846793005) +
            UWORD(1442695040888963407);
    return state;
}

slong random_index(ulong& state, slong length) noexcept {
    if (length <= 0) {
        return -1;
    }
    return static_cast<slong>(
            random_next(state) % static_cast<ulong>(length));
}

bool indices_contain(const std::vector<slong>& indices,
                     slong value) noexcept {
    for (slong index : indices) {
        if (index == value) {
            return true;
        }
    }
    return false;
}

void append_unique_index(std::vector<slong>& indices, slong value) {
    if (!indices_contain(indices, value)) {
        indices.push_back(value);
    }
}

void normalize_index_set(std::vector<slong>& indices) {
    std::sort(indices.begin(), indices.end());
    indices.erase(std::unique(indices.begin(), indices.end()),
                  indices.end());
}

bool same_index_set(std::vector<slong> left,
                    std::vector<slong> right) {
    normalize_index_set(left);
    normalize_index_set(right);
    return left == right;
}

bool supplement_pivots_if_empty(std::vector<slong>& pivots,
                                      const FactorBase& base,
                                      ulong& random_state) noexcept {
    if (!pivots.empty()) {
        return true;
    }
    if (base.length() <= 0) {
        return false;
    }
    for (slong i = 0; i < 5; ++i) {
        const slong index = random_index(random_state, base.length());
        if (index < 0) {
            return false;
        }
        append_unique_index(pivots, index);
    }
    normalize_index_set(pivots);
    return true;
}

bool build_random_base_indices(std::vector<slong>& out,
                                     const FactorBase& base,
                                     slong rand_exp,
                                     ulong& random_state) noexcept {
    out.clear();
    const slong length = base.length();
    if (base.parent() == nullptr || length <= 0 || rand_exp < 1) {
        return false;
    }

    const slong half_start = length / 2 + 1;
    const slong tail_start = length - 10 * (1 + rand_exp / 3);
    slong start = half_start > tail_start ? half_start : tail_start;
    if (start < 1) {
        start = 1;
    }
    slong target = length - start + 1;
    if (target < 1) {
        target = 1;
    }
    out.reserve(static_cast<std::size_t>(target));
    out.push_back(length - 1);

    PrimeIdeal prime(*base.parent());
    if (!prime.is_defined()) {
        return false;
    }
    std::vector<flint::Fmpz> minimums;
    flint::Fmpz rational_prime;
    if (!base.prime(prime, length - 1) ||
        !prime.rational_prime(flint::FmpzRef(rational_prime))) {
        return false;
    }
    minimums.push_back(std::move(rational_prime));

    for (slong i = length - 1;
         i > 0 && static_cast<slong>(out.size()) < target;) {
        --i;
        flint::Fmpz p;
        if (!base.prime(prime, i) ||
            !prime.rational_prime(flint::FmpzRef(p))) {
            return false;
        }
        bool repeated_minimum = false;
        for (const flint::Fmpz& seen : minimums) {
            if (flint::fmpz_equal(flint::FmpzConstRef(seen),
                                  flint::FmpzConstRef(p))) {
                repeated_minimum = true;
                break;
            }
        }
        if (prime.residue_degree() > 1 || repeated_minimum) {
            continue;
        }
        out.push_back(i);
        minimums.push_back(std::move(p));
    }

    while (static_cast<slong>(out.size()) < target) {
        const slong index = random_index(random_state, length);
        if (index < 0) {
            return false;
        }
        if (!indices_contain(out, index)) {
            out.push_back(index);
        }
    }
    return true;
}

class RandomIdealSearchEnvironment {
public:
    // Products of the walk with a base ideal take that prime's two-element
    // form from `forms` (multiply_by_factor_base_prime, entry = factor-base
    // index) when it is set.  The forms outlive reset and clear; they belong
    // to the caller, which keeps them for the order of every later reset.
    void use_prime_forms(std::vector<RandomProductPrimeForm>* forms) noexcept {
        prime_forms_ = forms;
    }

    bool reset(const Order& order,
               const FactorBase& factor_base,
               const std::vector<slong>& indices,
               flint::FmpzConstRef lower_bound,
               flint::FmpzConstRef upper_bound,
               ulong seed) noexcept {
        clear();
        if (indices.empty() || factor_base.parent() == nullptr ||
            !factor_base.parent()->has_same_data(order) ||
            flint::fmpz_sgn(lower_bound) < 0 ||
            flint::fmpz_sgn(upper_bound) < 0) {
            return false;
        }

        order_ = &order;
        random_state_ = seed;
        flint::fmpz_set(flint::FmpzRef(lower_bound_), lower_bound);
        flint::fmpz_set(flint::FmpzRef(upper_bound_), upper_bound);
        if (!random_ideal_.define(order) || !random_ideal_.one()) {
            return false;
        }

        PrimeIdeal prime(order);
        if (!prime.is_defined()) {
            return false;
        }
        base_.reserve(indices.size());
        inverse_numerators_.reserve(indices.size());
        inverse_denominators_.reserve(indices.size());
        base_indices_.reserve(indices.size());
        exponents_.assign(indices.size(), 0);
        for (slong index : indices) {
            if (index < 0 || index >= factor_base.length()) {
                return false;
            }
            // Inverses are built on first division (ensure_inverse_base);
            // most base ideals are never divided out of the walk.  The
            // reference `random_init` inverts eagerly (`map(inv, R.base)`);
            // this builds the same inverses lazily.
            base_.emplace_back(order);
            inverse_numerators_.emplace_back();
            inverse_denominators_.emplace_back();
            if (!base_.back().is_defined() ||
                !factor_base.prime(prime, index) ||
                !prime.get_ideal(base_.back())) {
                return false;
            }
            base_indices_.push_back(index);
        }

        flint::Fmpz norm;
        if (!random_ideal_.norm(flint::FmpzRef(norm))) {
            return false;
        }
        while (flint::fmpz_cmp(flint::FmpzConstRef(norm),
                               lower_bound) <= 0) {
            const slong index = random_index(
                    random_state_, static_cast<slong>(base_.size()));
            if (index < 0 || !multiply_random_by_base(index)) {
                return false;
            }
            ++exponents_[static_cast<std::size_t>(index)];
            if (!random_ideal_.norm(flint::FmpzRef(norm))) {
                return false;
            }
        }
        return true;
    }

    bool reset_from_state(const Order& order,
                          const FactorBase& factor_base,
                          detail::RandomIdealSearchState& state)
            noexcept {
        clear();
        if (!state.defined || state.base_indices.empty() ||
            state.base_indices.size() != state.exponents.size() ||
            factor_base.parent() == nullptr ||
            !factor_base.parent()->has_same_data(order) ||
            flint::fmpz_sgn(flint::FmpzConstRef(state.lower_bound)) < 0 ||
            flint::fmpz_sgn(flint::FmpzConstRef(state.upper_bound)) < 0) {
            return false;
        }

        const bool has_cached_environment =
                state.random_ideal.is_defined() &&
                state.base_ideals.size() == state.base_indices.size() &&
                state.inverse_base_numerators.size() ==
                        state.base_indices.size() &&
                state.inverse_base_denominators.size() ==
                        state.base_indices.size();

        order_ = &order;
        random_state_ = state.random_state;
        flint::fmpz_set(flint::FmpzRef(lower_bound_),
                        flint::FmpzConstRef(state.lower_bound));
        flint::fmpz_set(flint::FmpzRef(upper_bound_),
                        flint::FmpzConstRef(state.upper_bound));
        if (has_cached_environment) {
            base_indices_.swap(state.base_indices);
            exponents_.swap(state.exponents);
            base_.swap(state.base_ideals);
            inverse_numerators_.swap(state.inverse_base_numerators);
            inverse_denominators_.swap(state.inverse_base_denominators);
            random_ideal_.swap(state.random_ideal);
            state.defined = false;
            if (base_.empty() || base_indices_.empty() ||
                base_.size() != base_indices_.size() ||
                inverse_numerators_.size() != base_indices_.size() ||
                inverse_denominators_.size() != base_indices_.size() ||
                exponents_.size() != base_indices_.size() ||
                random_ideal_.parent() == nullptr ||
                !random_ideal_.parent()->has_same_data(order)) {
                clear();
                return false;
            }
            for (slong i = 0; i < static_cast<slong>(base_indices_.size());
                 ++i) {
                if (base_indices_[static_cast<std::size_t>(i)] < 0 ||
                    base_indices_[static_cast<std::size_t>(i)] >=
                            factor_base.length() ||
                    exponents_[static_cast<std::size_t>(i)] < 0) {
                    clear();
                    return false;
                }
            }
            return true;
        }

        if (!random_ideal_.define(order) || !random_ideal_.one()) {
            return false;
        }

        PrimeIdeal prime(order);
        if (!prime.is_defined()) {
            return false;
        }
        base_.reserve(state.base_indices.size());
        inverse_numerators_.reserve(state.base_indices.size());
        inverse_denominators_.reserve(state.base_indices.size());
        base_indices_.reserve(state.base_indices.size());
        exponents_ = state.exponents;
        for (slong index : state.base_indices) {
            if (index < 0 || index >= factor_base.length()) {
                return false;
            }
            // Inverses are built on first division (ensure_inverse_base);
            // most base ideals are never divided out of the walk.  The
            // reference `random_init` inverts eagerly (`map(inv, R.base)`);
            // this builds the same inverses lazily.
            base_.emplace_back(order);
            inverse_numerators_.emplace_back();
            inverse_denominators_.emplace_back();
            if (!base_.back().is_defined() ||
                !factor_base.prime(prime, index) ||
                !prime.get_ideal(base_.back())) {
                return false;
            }
            base_indices_.push_back(index);
        }

        if (state.random_ideal.is_defined()) {
            if (!random_ideal_.set(state.random_ideal)) {
                return false;
            }
        } else {
            for (slong i = 0; i < static_cast<slong>(exponents_.size());
                 ++i) {
                const slong exponent =
                        exponents_[static_cast<std::size_t>(i)];
                if (exponent < 0) {
                    return false;
                }
                for (slong k = 0; k < exponent; ++k) {
                    if (!multiply_random_by_base(i)) {
                        return false;
                    }
                }
            }
        }
        return true;
    }

    bool save_to_state(detail::RandomIdealSearchState& state)
            noexcept {
        if (order_ == nullptr || base_indices_.empty() ||
            base_indices_.size() != exponents_.size()) {
            return false;
        }
        state.defined = false;
        state.base_indices.clear();
        state.exponents.clear();
        state.base_ideals.clear();
        state.inverse_base_numerators.clear();
        state.inverse_base_denominators.clear();
        state.random_ideal.clear();
        state.base_indices.swap(base_indices_);
        state.exponents.swap(exponents_);
        state.base_ideals.swap(base_);
        state.inverse_base_numerators.swap(inverse_numerators_);
        state.inverse_base_denominators.swap(inverse_denominators_);
        state.random_ideal.swap(random_ideal_);
        flint::fmpz_set(flint::FmpzRef(state.lower_bound),
                        flint::FmpzConstRef(lower_bound_));
        flint::fmpz_set(flint::FmpzRef(state.upper_bound),
                        flint::FmpzConstRef(upper_bound_));
        state.random_state = random_state_;
        if (!state.random_ideal.is_defined() ||
            state.random_ideal.parent() == nullptr ||
            !state.random_ideal.parent()->has_same_data(*order_)) {
            return false;
        }
        state.defined = true;
        return true;
    }

    bool next(Ideal& out) noexcept {
        if (order_ == nullptr || !out.is_defined() ||
            !out.parent()->has_same_data(*order_)) {
            return false;
        }

        flint::Fmpz norm;
        if (!random_ideal_.norm(flint::FmpzRef(norm))) {
            return false;
        }

        slong delta = 0;
        if (flint::fmpz_cmp(flint::FmpzConstRef(norm),
                            flint::FmpzConstRef(upper_bound_)) >= 0) {
            delta = -1;
        } else if (flint::fmpz_cmp(flint::FmpzConstRef(norm),
                                   flint::FmpzConstRef(lower_bound_)) <= 0) {
            delta = 1;
        } else {
            delta = (random_next(random_state_) & UWORD(1)) == 0
                    ? WORD(-1)
                    : WORD(1);
        }

        slong index = -1;
        if (delta > 0) {
            index = random_index(random_state_,
                                       static_cast<slong>(base_.size()));
        } else {
            slong nonzero = 0;
            for (slong exponent : exponents_) {
                if (exponent != 0) {
                    ++nonzero;
                }
            }
            if (nonzero == 0) {
                return out.set(random_ideal_);
            }
            slong chosen = random_index(random_state_, nonzero);
            if (chosen < 0) {
                return false;
            }
            for (slong i = 0; i < static_cast<slong>(exponents_.size());
                 ++i) {
                if (exponents_[static_cast<std::size_t>(i)] == 0) {
                    continue;
                }
                if (chosen == 0) {
                    index = i;
                    break;
                }
                --chosen;
            }
        }
        if (index < 0) {
            return false;
        }

        exponents_[static_cast<std::size_t>(index)] += delta;
        if (delta > 0) {
            if (!multiply_random_by_base(index)) {
                return false;
            }
        } else if (!multiply_random_by_inverse_base(index)) {
            return false;
        }

        return out.set(random_ideal_);
    }

    bool extend_by_factor(flint::FmpzConstRef factor) noexcept {
        if (order_ == nullptr || flint::fmpz_sgn(factor) <= 0) {
            return false;
        }

        flint::fmpz_mul(flint::FmpzRef(lower_bound_),
                        flint::FmpzConstRef(lower_bound_), factor);
        flint::fmpz_mul(flint::FmpzRef(upper_bound_),
                        flint::FmpzConstRef(lower_bound_), factor);

        flint::Fmpz norm;
        if (!random_ideal_.norm(flint::FmpzRef(norm))) {
            return false;
        }
        while (flint::fmpz_cmp(flint::FmpzConstRef(norm),
                               flint::FmpzConstRef(lower_bound_)) < 0) {
            const slong index = random_index(
                    random_state_, static_cast<slong>(base_.size()));
            if (index < 0 || !multiply_random_by_base(index)) {
                return false;
            }
            ++exponents_[static_cast<std::size_t>(index)];
            if (!random_ideal_.norm(flint::FmpzRef(norm))) {
                return false;
            }
        }
        return true;
    }

    slong base_length() const noexcept {
        return static_cast<slong>(base_.size());
    }

private:
    void clear() noexcept {
        order_ = nullptr;
        base_.clear();
        inverse_numerators_.clear();
        inverse_denominators_.clear();
        base_indices_.clear();
        exponents_.clear();
        random_ideal_.clear();
        flint::fmpz_zero(flint::FmpzRef(lower_bound_));
        flint::fmpz_zero(flint::FmpzRef(upper_bound_));
        random_state_ = 0;
    }

    bool multiply_random_by_base(slong index) noexcept {
        if (order_ == nullptr || index < 0 ||
            index >= static_cast<slong>(base_.size())) {
            return false;
        }
        const std::size_t i = static_cast<std::size_t>(index);
        Ideal product(*order_);
        if (!product.is_defined()) {
            return false;
        }
        // The same ideal and stored state as product.multiply(random_ideal_,
        // base_[i]); see multiply_by_factor_base_prime.
        if (prime_forms_ != nullptr && i < base_indices_.size()) {
            if (!multiply_by_factor_base_prime(product, random_ideal_,
                                               base_[i], base_indices_[i],
                                               *prime_forms_)) {
                return false;
            }
        } else if (!product.multiply(random_ideal_, base_[i])) {
            return false;
        }
        random_ideal_.swap(product);
        return true;
    }

    bool ensure_inverse_base(slong index) noexcept {
        if (order_ == nullptr || index < 0 ||
            index >= static_cast<slong>(base_.size()) ||
            inverse_numerators_.size() != base_.size() ||
            inverse_denominators_.size() != base_.size()) {
            return false;
        }
        const std::size_t i = static_cast<std::size_t>(index);
        if (inverse_numerators_[i].has_hnf()) {
            return true;
        }
        // Every search-base ideal is a prime ideal of a maximal order, so
        // the prime-ideal route gives p P^{-1} / p directly.  It returns
        // exactly the normalized numerator and denominator of
        // FractionalIdeal::invert, which remains the route for any input it
        // declines.
        Ideal numerator(*order_);
        flint::Fmpz den;
        if (!numerator.is_defined()) {
            return false;
        }
        if (!detail::prime_ideal_inverse_num_den(numerator,
                                                 flint::FmpzRef(den),
                                                 base_[i])) {
            FractionalIdeal base_fractional(*order_);
            FractionalIdeal inverse(*order_);
            if (!base_fractional.is_defined() || !inverse.is_defined() ||
                !detail::set_integral_ideal_known_hnf(base_fractional,
                                                      base_[i]) ||
                !inverse.invert(base_fractional) ||
                !inverse.get_integral_den(numerator, flint::FmpzRef(den))) {
                return false;
            }
        }
        inverse_numerators_[i].swap(numerator);
        inverse_denominators_[i].swap(den);
        return true;
    }

    bool multiply_random_by_inverse_base(slong index) noexcept {
        if (order_ == nullptr || index < 0 ||
            index >= static_cast<slong>(inverse_numerators_.size())) {
            return false;
        }
        if (!ensure_inverse_base(index)) {
            return false;
        }
        // reference `random_get` (src/NumFieldOrd/NfOrd/Ideal/Ideal.jl) takes `simplify(rand * ibase[i]).num`.  With
        // ibase[i] = N / d and P_i | rand (its exponent is positive),
        // rand * N = d * (rand / P_i), so dividing that integral product by d
        // gives the same integral ideal without re-validating fractional
        // HNFs.  multiply_integral_ideal_by_element rejects a nonintegral
        // result.
        const Ideal& inverse_numerator =
                inverse_numerators_[static_cast<std::size_t>(index)];
        const flint::Fmpz& den =
                inverse_denominators_[static_cast<std::size_t>(index)];
        Ideal scaled_quotient(*order_);
        Ideal quotient(*order_);
        const NumberField* field = order_->parent();
        if (field == nullptr || !scaled_quotient.is_defined() ||
            !quotient.is_defined() ||
            flint::fmpz_sgn(flint::FmpzConstRef(den)) <= 0 ||
            !scaled_quotient.multiply(random_ideal_, inverse_numerator)) {
            return false;
        }
        // Defensive: a proper prime's inverse always has den > 1, so this
        // shortcut should not run.
        if (flint::fmpz_is_one(flint::FmpzConstRef(den))) {
            random_ideal_.swap(scaled_quotient);
            return true;
        }
        Element den_inverse(*field);
        flint::FmpqPoly constant;
        ::fmpq_poly_set_fmpz(constant.raw(), den.raw());
        ::fmpq_poly_inv(constant.raw(), constant.raw());
        if (!den_inverse.is_defined() ||
            !den_inverse.set_fmpq_poly(flint::FmpqPolyConstRef(constant)) ||
            !detail::multiply_integral_ideal_by_element(
                    quotient, scaled_quotient, den_inverse)) {
            return false;
        }
        random_ideal_.swap(quotient);
        return true;
    }

    const Order* order_ = nullptr;
    std::vector<Ideal> base_;
    // inverse_numerators_[i] / inverse_denominators_[i] is base_[i]^{-1};
    // undefined numerators are not built yet.
    std::vector<Ideal> inverse_numerators_;
    std::vector<flint::Fmpz> inverse_denominators_;
    std::vector<slong> base_indices_;
    std::vector<slong> exponents_;
    Ideal random_ideal_;
    flint::Fmpz lower_bound_;
    flint::Fmpz upper_bound_;
    ulong random_state_ = 0;
    std::vector<RandomProductPrimeForm>* prime_forms_ = nullptr;
};

bool build_random_factor_base_product(
        Ideal& out,
        flint::FmpzMatRef factor_base_row,
        const FactorBase& base,
        slong sequence_index,
        ulong seed,
        const DiagnosticsContext* diagnostics) noexcept {
    const Order* order = base.parent();
    if (order == nullptr || out.parent() == nullptr ||
        !out.parent()->has_same_data(*order) || base.length() <= 0 ||
        sequence_index < 0 || flint::fmpz_mat_nrows(factor_base_row) != 1 ||
        flint::fmpz_mat_ncols(factor_base_row) != base.length()) {
        return false;
    }

    ulong random_state = seed;
    std::vector<slong> random_base_indices;
    flint::Fmpz discriminant;
    flint::Fmpz lower_bound;
    if (!build_random_base_indices(
                random_base_indices, base, WORD(1), random_state) ||
        !order->discriminant(flint::FmpzRef(discriminant))) {
        return false;
    }
    flint::fmpz_abs(flint::FmpzRef(discriminant),
                    flint::FmpzConstRef(discriminant));
    fmpz_sqrt(lower_bound.raw(), discriminant.raw());

    RandomIdealSearchEnvironment environment;
    Ideal candidate(*order);
    if (!candidate.is_defined() ||
        !environment.reset(*order, base, random_base_indices,
                           flint::FmpzConstRef(lower_bound),
                           flint::FmpzConstRef(discriminant), random_state)) {
        return false;
    }
    for (slong i = 0; i <= sequence_index; ++i) {
        if (!environment.next(candidate)) {
            return false;
        }
    }

    flint::FmpzMat candidate_row(1, base.length());
    if (!ideal_factor_over_base(flint::FmpzMatRef(candidate_row), candidate,
                                base, diagnostics)) {
        return false;
    }
    out.swap(candidate);
    flint::fmpz_mat_set(factor_base_row,
                        flint::FmpzMatConstRef(candidate_row));
    return true;
}

bool factor_base_prime_power_ideal(Ideal& out,
                                   const FactorBase& base,
                                   PrimeIdeal& prime,
                                   Ideal& factor,
                                   Ideal& product,
                                   slong index,
                                   slong exponent,
                                   std::vector<RandomProductPrimeForm>*
                                           prime_forms = nullptr) noexcept {
    if (index < 0 || index >= base.length() || exponent < 0) {
        return false;
    }
    if (exponent == 0) {
        return out.one();
    }
    if (!base.prime(prime, index) || !prime.get_ideal(factor) ||
        !out.set(factor)) {
        return false;
    }
    for (slong i = 1; i < exponent; ++i) {
        // The same ideal and stored state as product.multiply(out, factor).
        if (!(prime_forms != nullptr
                      ? multiply_by_factor_base_prime(product, out, factor,
                                                      index, *prime_forms)
                      : product.multiply(out, factor))) {
            return false;
        }
        out.swap(product);
    }
    return true;
}

bool index_is_coprime_to_h(slong exponent,
                                 flint::FmpzConstRef h) noexcept {
    if (exponent <= 0 || flint::fmpz_sgn(h) <= 0) {
        return true;
    }
    const ulong reduced = flint::fmpz_fdiv_ui(h, static_cast<ulong>(exponent));
    return std::gcd(static_cast<ulong>(exponent), reduced) == UWORD(1);
}

bool pivot_search_reuses_pass_random_ideal(slong degree) noexcept {
    return degree >= kPassRandomIdealMinDegree;
}

// The random-walk ideal of one pass over the pivots, when the pass reuses
// one (pivot_search_reuses_pass_random_ideal).
struct PassRandomIdeal {
    Ideal ideal;
    bool drawn = false;
};

bool collect_pivot_lll_ideal(
        ClassGroupContext& context,
        const Order& order,
        const FactorBase& base,
        slong pivot_index,
        slong rand_exp,
        RandomIdealSearchEnvironment& random_env,
        PassRandomIdeal* pass_random_ideal,
        NormPrefilter* norm_prefilter,
        slong target_relation_kernel_units,
        const ClassGroupRelationOptions& options,
        slong& candidates_tried,
        slong& accepted_relations,
        bool& goal_reached,
        bool& partial_throttle_exit,
        IdealLatticeRoundedEmbeddingCache* lll_cache = nullptr,
        SmallLllTorsionOrbit* torsion_orbit = nullptr,
        std::vector<RandomProductPrimeForm>* prime_forms = nullptr) noexcept {
    const DiagnosticsContext* diagnostics = context.diagnostics();
    SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::class_group,
                        "class_group.pivot_lll_ideal");
    if (goal_reached || partial_throttle_exit ||
        candidates_tried >= options.max_candidates ||
        accepted_relations >= options.max_relations ||
        base.length() <= 0) {
        return true;
    }
    if (pivot_index < 0 || pivot_index >= base.length()) {
        return false;
    }

    PrimeIdeal prime(order);
    Ideal pivot_power(order);
    Ideal pivot_factor(order);
    Ideal pivot_product(order);
    Ideal search_ideal(order);
    if (!prime.is_defined() || !pivot_power.is_defined() ||
        !pivot_factor.is_defined() || !pivot_product.is_defined() ||
        !search_ideal.is_defined()) {
        return false;
    }
    // The per-pivot random ideal is only needed when no pass ideal is given.
    Ideal random_ideal;
    if (pass_random_ideal == nullptr && !random_ideal.define(order)) {
        return false;
    }

    // pass_random_ideal set (degree >= kPassRandomIdealMinDegree): one
    // random ideal R per pass over the pivots.  The first pivot of the pass
    // that searches draws it and the later pivots of the pass reuse it, as
    // the reference 2.17.3 buch2.c:rnd_rel (2648-2672) draws R once with
    // get_random_ideal and then searches idealHNF_mul(nf, R, P) for every P
    // of L_jid.  Otherwise each pivot draws a new R, as the reference
    // `class_group_new_relations_via_lll` calls random_get inside its pivot
    // loop.
    Ideal& search_random_ideal = pass_random_ideal != nullptr
            ? pass_random_ideal->ideal
            : random_ideal;
    if (pass_random_ideal == nullptr || !pass_random_ideal->drawn) {
        SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::class_group,
                            "class_group.pivot_lll_ideal.random_next");
        if (!random_env.next(search_random_ideal)) {
            return false;
        }
        if (pass_random_ideal != nullptr) {
            pass_random_ideal->drawn = true;
        }
    }
    {
        SILEX_PROFILE_SCOPE(
                diagnostics, DiagnosticsModule::class_group,
                "class_group.pivot_lll_ideal.pivot_power");
        if (!factor_base_prime_power_ideal(
                    pivot_power, base, prime, pivot_factor, pivot_product,
                    pivot_index, rand_exp, prime_forms)) {
            return false;
        }
    }
    {
        SILEX_PROFILE_SCOPE(diagnostics, DiagnosticsModule::class_group,
                            "class_group.pivot_lll_ideal.multiply");
        // With rand_exp = 1 the pivot power is the pivot prime itself, whose
        // two-element form the product takes from prime_forms: the same
        // ideal and stored state as search_ideal.multiply (see
        // multiply_by_factor_base_prime).
        if (!(prime_forms != nullptr && rand_exp == 1
                      ? multiply_by_factor_base_prime(
                                search_ideal, search_random_ideal,
                                pivot_power, pivot_index, *prime_forms)
                      : search_ideal.multiply(search_random_ideal,
                                              pivot_power))) {
            return false;
        }
    }

    const slong max_good = context.relation_rank() > 0 &&
                    base.length() < 2 * context.relation_rank()
            ? WORD(1)
            : WORD(-1);
    {
        SILEX_PROFILE_SCOPE(
                diagnostics, DiagnosticsModule::class_group,
                "class_group.pivot_lll_ideal.collect_small_lll");
        if (!collect_order_small_lll_relations(
                    context, order, search_ideal, norm_prefilter,
                    target_relation_kernel_units, options,
                    candidates_tried, accepted_relations, goal_reached,
                    partial_throttle_exit,
                    ClassGroupRelationSource::RandomProduct, max_good,
                    lll_cache, torsion_orbit)) {
            return false;
        }
    }

    return true;
}

namespace {

// Sets refill_relation_phase of `storage` (the phase in which the
// keep_nonduplicate append runs the torsion-redundant pair test) for the
// guard's lifetime and restores the previous value on every exit; no-op for
// nullptr.
struct PairRelationPhaseMark {
    ClassGroupContextStorage* storage;
    bool previous;
    explicit PairRelationPhaseMark(ClassGroupContextStorage* s) noexcept
        : storage(s), previous(s != nullptr && s->refill_relation_phase) {
        if (storage != nullptr) {
            storage->refill_relation_phase = true;
        }
    }
    ~PairRelationPhaseMark() noexcept {
        if (storage != nullptr) {
            storage->refill_relation_phase = previous;
        }
    }
    PairRelationPhaseMark(const PairRelationPhaseMark&) = delete;
    PairRelationPhaseMark& operator=(const PairRelationPhaseMark&) = delete;
};

}  // namespace

}  // namespace detail::relation_search

using namespace detail::relation_search;

bool ClassGroupContext::pivot_info_(flint::FmpzRef h,
                                          std::vector<slong>& pivots)
        noexcept {
    SILEX_PROFILE_SCOPE(diagnostics_, DiagnosticsModule::class_group,
                        "class_group.pivot_info");
    pivots.clear();
    if (!has_factor_base() || h.raw() == nullptr) {
        return false;
    }

    const slong n = generator_count();
    flint::fmpz_zero(h);
    if (relation_rank() < n) {
        if (!sync_row_module_checkpoint_()) {
            return false;
        }
        std::vector<char> covered;
        if (!detail::hnf_row_pivot_column_flags(covered, row_module_, n)) {
            return false;
        }
        for (slong index = 0; index < n; ++index) {
            if (covered[static_cast<std::size_t>(index)] == 0) {
                pivots.push_back(index);
            }
        }
        return true;
    }

    if (!sync_row_module_checkpoint_() || !row_module_.full_rank_index(h)) {
        return false;
    }

    flint::FmpzMat hnf(n, n);
    if (!row_module_.get_hnf_rows(flint::FmpzMatRef(hnf))) {
        return false;
    }
    for (slong row = 0; row < n; ++row) {
        slong pivot_col = -1;
        for (slong col = 0; col < n; ++col) {
            if (!flint::fmpz_is_zero(
                        flint::fmpz_mat_entry(
                                flint::FmpzMatConstRef(hnf), row, col))) {
                pivot_col = col;
                break;
            }
        }
        if (pivot_col < 0) {
            return false;
        }
        if (!flint::fmpz_is_one(
                    flint::fmpz_mat_entry(
                            flint::FmpzMatConstRef(hnf), row, pivot_col))) {
            pivots.push_back(pivot_col);
        }
    }
    return true;
}


bool ClassGroupContext::run_lll_relation_route_(
        const Order& order,
        flint::FmpzConstRef factor_base_bound,
        const detail::ClassGroupRelationOptions& options,
        bool emit_norm_prefilter_profile_event,
        bool accept_tentative_presentation,
        bool extension_only) noexcept {
    const DiagnosticsContext* active_diagnostics =
            options.diagnostics != nullptr ? options.diagnostics : diagnostics_;
    SILEX_PROFILE_SCOPE(active_diagnostics, DiagnosticsModule::class_group,
                        "class_group.relation_route");
    if (private_storage_ == nullptr) {
        return false;
    }
    detail::ClassGroupContextStorage& route_storage = *private_storage_;
    route_storage.lll_route_budget_cap = detail::RelationSearchBudgetCap::none;
    struct GeneratorRelationPolicyGuard {
        ClassGroupContext& context;
        ClassGroupContext::DependentRelationPolicy previous;

        GeneratorRelationPolicyGuard(
                ClassGroupContext& context_value,
                ClassGroupContext::DependentRelationPolicy policy) noexcept
            : context(context_value),
              previous(context_value.generator_relation_policy_) {
            context.generator_relation_policy_ = policy;
        }

        ~GeneratorRelationPolicyGuard() noexcept {
            context.generator_relation_policy_ = previous;
        }
    } generator_relation_policy_guard(
            *this, DependentRelationPolicy::keep_nonduplicate);

    relation_kernel_units_target_ = options.target_relation_kernel_units;
    configure_partial_relations_(options);
    // Relation rounds of the capped Galois-image rule (relation_candidate.cpp,
    // the Galois-image step): the order small-LLL phase is one round, each
    // pass of the outer loop below another; the guard ends the last.
    struct GaloisImageRoundGuard {
        ClassGroupContext& context;
        ~GaloisImageRoundGuard() noexcept {
            detail::ClassGroupRelationSearchAccess::start_galois_image_round(
                    context, WORD(-1));
        }
    } galois_image_round_guard{*this};
    detail::ClassGroupRelationSearchAccess::start_galois_image_round(
            *this, extension_only ? options.extension_relation_target : 2);
    // Galois images on a field not defined by Phi_n or psi_n
    // (ClassGroupRelationSearchAccess::small_field_galois_images): only
    // while this route runs on the grh small-field Galois-image retry
    // (ClassUnitTransactionContext::grh_small_field_galois_images), never on
    // the first small-field attempt, the minimum-size base or outside a
    // transaction.  Source: reference buch2.c 2.17.3 add_rel (lines
    // 2380-2410) adds the images of every relation on a field with
    // automorphisms.
    struct SmallFieldGaloisImageGuard {
        ClassGroupContext& context;
        ~SmallFieldGaloisImageGuard() noexcept {
            static_cast<void>(detail::ClassGroupRelationSearchAccess::
                                      set_small_field_galois_images(
                                              context, nullptr));
        }
    } small_field_galois_image_guard{*this};
    if (class_unit_transaction_context_ != nullptr &&
        class_unit_transaction_context_->grh_small_field_galois_images !=
                nullptr &&
        !detail::ClassGroupRelationSearchAccess::
                set_small_field_galois_images(
                        *this, class_unit_transaction_context_
                                       ->grh_small_field_galois_images)) {
        return false;
    }
    // reference's LLL route stops at `single_env` /
    // `class_group_new_relations_via_lll` source boundaries, not when the
    // native presentation target first becomes available.
    constexpr slong source_loop_target_units = WORD_MAX;

    NormPrefilter norm_prefilter;
    if (emit_norm_prefilter_profile_event) {
        SILEX_PROFILE_EVENT(active_diagnostics, DiagnosticsModule::class_group,
                            "class_group.build_norm_prefilter");
    }
    {
        SILEX_PROFILE_SCOPE(
                active_diagnostics, DiagnosticsModule::class_group,
                "class_group.route.build_norm_prefilter");
        if (!build_norm_prefilter(norm_prefilter, base_, factor_base_bound,
                                  route_storage.use_partial_relations,
                                  &route_storage.split_prime_search_memo)) {
            return false;
        }
    }

    Ideal order_ideal(order);
    {
        SILEX_PROFILE_SCOPE(active_diagnostics,
                            DiagnosticsModule::class_group,
                            "class_group.route.order_ideal_one");
        if (!order_ideal.is_defined() || !order_ideal.one()) {
            return false;
        }
    }

    // Exact torsion-orbit data for skipping small-LLL candidates that are
    // root-of-unity multiples of an earlier smooth candidate of the same
    // ideal (inactive unless the field is totally complex with w > 2).
    detail::relation_search::SmallLllTorsionOrbit torsion_orbit;
    {
        SILEX_PROFILE_SCOPE(active_diagnostics,
                            DiagnosticsModule::class_group,
                            "class_group.route.small_lll_torsion_orbit");
        detail::relation_search::build_small_lll_torsion_orbit(
                torsion_orbit, order, &norm_prefilter);
    }

    // Per-order rounded embedding, order Gram and route-check result, kept
    // in the context so every per-ideal reduction of this and later route
    // slices of the context shares them.
    IdealLatticeRoundedEmbeddingCache& lll_cache =
            route_storage.lll_rounded_embedding_cache;
    slong candidates_tried = 0;
    // Galois-image relations are left out of the relation cap and kernel
    // images out of the kernel-unit target (relation_candidate.cpp, the
    // Galois-image step); off the cyclotomic image route these are the
    // plain counts.
    slong accepted_relations =
            detail::ClassGroupRelationSearchAccess::capped_relation_count(
                    *this);
    bool goal_reached = !extension_only && has_presentation() &&
            target_relation_kernel_unit_count(*this) >=
                    options.target_relation_kernel_units;
    bool partial_throttle_exit = false;
    bool search_ok = true;
    if (!extension_only && !goal_reached) {
        SILEX_PROFILE_EVENT(active_diagnostics, DiagnosticsModule::class_group,
                            "class_group.order_small_lll_phase");
        SILEX_PROFILE_SCOPE(active_diagnostics,
                            DiagnosticsModule::class_group,
                            "class_group.route.order_small_lll");
        search_ok = collect_order_small_lll_relations(
                *this, order, order_ideal, &norm_prefilter,
                source_loop_target_units, options,
                candidates_tried, accepted_relations, goal_reached,
                partial_throttle_exit, ClassGroupRelationSource::Search,
                WORD(-1), &lll_cache, &torsion_orbit);
    }
    if (search_ok && (extension_only || !goal_reached) &&
        !partial_throttle_exit) {
        flint::Fmpz h;
        std::vector<slong> pivots;
        {
            SILEX_PROFILE_SCOPE(active_diagnostics,
                                DiagnosticsModule::class_group,
                                "class_group.route.initial_pivot_info");
            if (!pivot_info_(flint::FmpzRef(h), pivots)) {
                return false;
            }
        }
        if (!extension_only &&
            flint::fmpz_is_one(flint::FmpzConstRef(h))) {
            SILEX_PROFILE_SCOPE(active_diagnostics,
                                DiagnosticsModule::class_group,
                                "class_group.route.initial_publish");
            goal_reached = publish_and_check_compute_goal(
                    *this, options.target_relation_kernel_units,
                    options.requested_certification);
        }
        SILEX_PROFILE_EVENT(active_diagnostics, DiagnosticsModule::class_group,
                            "class_group.new_relations_via_lll");
        if (extension_only || !goal_reached) {
            ulong random_state = relation_search_phase_seed(
                    *this, base_.length(), kLllRoutePhase, WORD(0));
            {
                SILEX_PROFILE_SCOPE(
                        active_diagnostics, DiagnosticsModule::class_group,
                        "class_group.route.supplement_pivots");
                if (!supplement_pivots_if_empty(
                            pivots, base_, random_state)) {
                    return false;
                }
            }

            slong rand_exp = 1;
            {
                SILEX_PROFILE_SCOPE(
                        active_diagnostics, DiagnosticsModule::class_group,
                        "class_group.route.select_rand_exp");
                if (flint::fmpz_sgn(flint::FmpzConstRef(h)) > 0) {
                    ++rand_exp;
                    while (!index_is_coprime_to_h(
                            rand_exp, flint::FmpzConstRef(h))) {
                        ++rand_exp;
                    }
                }
            }

            std::vector<slong> random_base_indices;
            {
                SILEX_PROFILE_SCOPE(
                        active_diagnostics, DiagnosticsModule::class_group,
                        "class_group.route.random_base_indices");
                if (!build_random_base_indices(
                            random_base_indices, base_, rand_exp,
                            random_state)) {
                    return false;
                }
            }

            flint::Fmpz discriminant;
            flint::Fmpz lower_bound;
            {
                SILEX_PROFILE_SCOPE(
                        active_diagnostics, DiagnosticsModule::class_group,
                        "class_group.route.discriminant_bounds");
                if (!order.discriminant(flint::FmpzRef(discriminant))) {
                    return false;
                }
                flint::fmpz_abs(flint::FmpzRef(discriminant),
                                flint::FmpzConstRef(discriminant));
                fmpz_sqrt(lower_bound.raw(), discriminant.raw());
            }

            RandomIdealSearchEnvironment random_env;
            if (!route_storage.lll_prime_forms_order.has_same_data(order)) {
                route_storage.lll_prime_forms.clear();
                // A copy shares the order's data, so has_same_data holds
                // exactly for this order.
                route_storage.lll_prime_forms_order = order;
            }
            random_env.use_prime_forms(&route_storage.lll_prime_forms);
            {
                SILEX_PROFILE_SCOPE(
                        active_diagnostics, DiagnosticsModule::class_group,
                        "class_group.route.random_env_setup");
                if (route_storage.random_ideal_search_state.defined) {
                    flint::Fmpz extension_factor;
                    flint::fmpz_set_ui(flint::FmpzRef(extension_factor), 2);
                    {
                        SILEX_PROFILE_SCOPE(
                                active_diagnostics,
                                DiagnosticsModule::class_group,
                                "class_group.route.random_env_reset_from_state");
                        if (!random_env.reset_from_state(
                                    order, base_,
                                    route_storage.random_ideal_search_state)) {
                            return false;
                        }
                    }
                    {
                      SILEX_PROFILE_SCOPE(
                          active_diagnostics, DiagnosticsModule::class_group,
                          "class_group.route.random_env_extend_factor");
                      if (!random_env.extend_by_factor(
                              flint::FmpzConstRef(extension_factor))) {
                        return false;
                      }
                    }
                } else {
                  SILEX_PROFILE_SCOPE(
                      active_diagnostics, DiagnosticsModule::class_group,
                      "class_group.route.random_env_initial_reset");
                  if (!random_env.reset(order, base_, random_base_indices,
                                        flint::FmpzConstRef(lower_bound),
                                        flint::FmpzConstRef(discriminant),
                                        random_state)) {
                    return false;
                  }
                }
            }

            // Storage for the random ideal of each pass over the pivots,
            // defined only when the passes reuse one.
            PassRandomIdeal pass_random_ideal_storage;
            PassRandomIdeal* pass_random_ideal = nullptr;
            if (pivot_search_reuses_pass_random_ideal(order.degree())) {
                if (!pass_random_ideal_storage.ideal.define(order)) {
                    return false;
                }
                pass_random_ideal = &pass_random_ideal_storage;
            }

            auto route_budget_exhausted = [&]() noexcept {
              return (!extension_only && goal_reached) ||
                     partial_throttle_exit ||
                     candidates_tried >= options.max_candidates ||
                     accepted_relations >= options.max_relations;
            };

            bool source_loop_returned = false;
            // reference class_group_new_relations_via_lll collects 2
            // relations per round and returns after 2 once h > 0.  An
            // extension slice may ask for more (extension_relation_target,
            // raised by the grh class/unit loop when its validation
            // keeps repeating); the target 2 is the reference loop unchanged.
            const slong relation_target =
                    extension_only ? options.extension_relation_target : 2;
            {
              SILEX_PROFILE_SCOPE(active_diagnostics,
                                  DiagnosticsModule::class_group,
                                  "class_group.route.outer_loop");
              while (!route_budget_exhausted() && !source_loop_returned) {
                const slong relation_start = relation_count();
                detail::ClassGroupRelationSearchAccess::
                        start_galois_image_round(*this, relation_target);
                while (!route_budget_exhausted() &&
                       relation_count() - relation_start < relation_target &&
                       !source_loop_returned) {
                  std::vector<slong> pivot_order;
                  {
                    SILEX_PROFILE_SCOPE(active_diagnostics,
                                        DiagnosticsModule::class_group,
                                        "class_group.route.pivot_order");
                    pivot_order = pivots;
                    const bool sort_reverse =
                        10 * relation_rank() < 9 * base_.length();
                    std::sort(pivot_order.begin(), pivot_order.end());
                    if (sort_reverse) {
                      std::reverse(pivot_order.begin(), pivot_order.end());
                    }
                  }

                  if (pass_random_ideal != nullptr) {
                    pass_random_ideal->drawn = false;
                  }
                  for (slong pivot_index : pivot_order) {
                    if (route_budget_exhausted()) {
                      break;
                    }
                    {
                      SILEX_PROFILE_SCOPE(
                          active_diagnostics, DiagnosticsModule::class_group,
                          "class_group.route.collect_pivot");
                      if (!collect_pivot_lll_ideal(
                              *this, order, base_, pivot_index, rand_exp,
                              random_env, pass_random_ideal, &norm_prefilter,
                              source_loop_target_units, options,
                              candidates_tried, accepted_relations,
                              goal_reached, partial_throttle_exit,
                              &lll_cache, &torsion_orbit,
                              &route_storage.lll_prime_forms)) {
                        search_ok = false;
                        break;
                      }
                    }
                    if (route_budget_exhausted()) {
                      break;
                    }

                    if (flint::fmpz_is_zero(flint::FmpzConstRef(h)) &&
                        relation_rank() == base_.length()) {
                      std::vector<slong> refreshed_pivots;
                      {
                        SILEX_PROFILE_SCOPE(
                            active_diagnostics, DiagnosticsModule::class_group,
                            "class_group.route.rank_full_pivot_refresh");
                        if (!pivot_info_(flint::FmpzRef(h),
                                               refreshed_pivots)) {
                          return false;
                        }
                      }
                      if (flint::fmpz_sgn(flint::FmpzConstRef(h)) > 0) {
                        break;
                      }
                    }

                    const slong relation_delta =
                        relation_count() - relation_start;
                    if (flint::fmpz_sgn(flint::FmpzConstRef(h)) > 0 &&
                        relation_delta >= relation_target) {
                      source_loop_returned = true;
                      break;
                    }
                    if (flint::fmpz_is_zero(flint::FmpzConstRef(h)) &&
                        relation_delta >
                            static_cast<slong>(pivots.size()) + 2) {
                      break;
                    }
                  }
                  if (!search_ok || pivot_order.empty()) {
                    break;
                  }
                }
                if (!search_ok || route_budget_exhausted() ||
                    source_loop_returned) {
                  break;
                }

                std::vector<slong> pivots_new;
                {
                  SILEX_PROFILE_SCOPE(
                      active_diagnostics, DiagnosticsModule::class_group,
                      "class_group.route.eval_pivot_info");
                  if (!pivot_info_(flint::FmpzRef(h), pivots_new)) {
                    return false;
                  }
                  normalize_index_set(pivots_new);
                }

                if (same_index_set(pivots_new, pivots)) {
                  {
                    SILEX_PROFILE_SCOPE(
                        active_diagnostics, DiagnosticsModule::class_group,
                        "class_group.route.same_pivot_update");
                    if (flint::fmpz_sgn(flint::FmpzConstRef(h)) > 0) {
                      if (!random_env.extend_by_factor(
                              flint::FmpzConstRef(lower_bound))) {
                        return false;
                      }
                    }
                    ++rand_exp;
                    if (rand_exp > 13) {
                      rand_exp = 13;
                    }
                    if (flint::fmpz_sgn(flint::FmpzConstRef(h)) > 0) {
                      while (!index_is_coprime_to_h(
                          rand_exp, flint::FmpzConstRef(h))) {
                        ++rand_exp;
                      }
                    }
                  }
                }
                pivots.swap(pivots_new);
                if (flint::fmpz_is_one(flint::FmpzConstRef(h))) {
                  if (extension_only) {
                    source_loop_returned = true;
                    break;
                  }
                  {
                    SILEX_PROFILE_SCOPE(active_diagnostics,
                                        DiagnosticsModule::class_group,
                                        "class_group.route.loop_publish");
                    goal_reached = publish_and_check_compute_goal(
                        *this, options.target_relation_kernel_units,
                        options.requested_certification);
                  }
                  if (goal_reached) {
                    break;
                  }
                  {
                    SILEX_PROFILE_SCOPE(
                        active_diagnostics, DiagnosticsModule::class_group,
                        "class_group.route.loop_supplement_pivots");
                    if (!supplement_pivots_if_empty(pivots, base_,
                                                          random_state)) {
                      return false;
                    }
                  }
                }
              }
            }
            {
                SILEX_PROFILE_SCOPE(active_diagnostics,
                                    DiagnosticsModule::class_group,
                                    "class_group.route.save_random_env");
                if (!random_env.save_to_state(
                            route_storage.random_ideal_search_state)) {
                    return false;
                }
            }
        }
    }

    if (search_ok) {
        accepted_relations =
                detail::ClassGroupRelationSearchAccess::capped_relation_count(
                        *this);
        if (!extension_only && !goal_reached && has_presentation() &&
            target_relation_kernel_unit_count(*this) >=
                    options.target_relation_kernel_units) {
            goal_reached = true;
        }
    }

    // Record the cap that stopped a slice short of its goal: the search
    // loops above, the small-LLL phase and the pivot collectors all stop on
    // these two tests (route_budget_exhausted).  A partial-relation
    // throttle stop is not a budget, and the caps are unlimited by default.
    if (search_ok && !goal_reached && !partial_throttle_exit) {
        route_storage.lll_route_budget_cap =
                detail::relation_search_budget_cap_reached(
                        candidates_tried, options.max_candidates,
                        accepted_relations, options.max_relations);
    }
    // The run's transaction keeps any cap reached, for a proven
    // computation that gives up later.
    if (search_ok) {
        detail::note_relation_search_budget_cap(
                class_unit_transaction_context_,
                detail::relation_search_budget_cap_reached(
                        candidates_tried, options.max_candidates,
                        accepted_relations, options.max_relations));
    }

    SILEX_LOG(active_diagnostics, DiagnosticsModule::class_group,
              LogLevel::detail,
              goal_reached
                      ? "route deterministic LLL slice reached goal"
                      : (accept_tentative_presentation && has_presentation())
                                ? "route deterministic LLL slice kept "
                                  "tentative presentation"
                                : "route deterministic LLL slice "
                                  "incomplete");
    return search_ok &&
           (goal_reached ||
            (accept_tentative_presentation && has_presentation()));
}


bool ClassGroupContext::compute_tentative_candidate_(
        const Order& order,
        flint::FmpzConstRef factor_base_bound,
        const detail::ClassGroupRelationOptions& options) noexcept {
    const DiagnosticsContext* active_diagnostics =
            options.diagnostics != nullptr ? options.diagnostics : diagnostics_;
    SILEX_PROFILE_SCOPE(active_diagnostics, DiagnosticsModule::class_group,
                        "class_group.compute_tentative_candidate");
    if (private_storage_ != nullptr) {
        private_storage_->lll_route_budget_cap =
                detail::RelationSearchBudgetCap::none;
    }
    if (!detail::order_has_parented_basis(order) || !order.is_maximal() ||
        options.coordinate_search_radius < 1 ||
        options.ideal_search_radius < 0 ||
        options.target_relation_kernel_units < 0 ||
        options.post_finite_refinement_phase_budget < 0 ||
        options.max_candidates < 0 || options.max_relations < 0 ||
        (options.relation_saturation_aux_prime_bound != 0 &&
         options.relation_saturation_aux_prime_bound < 2) ||
        options.relation_saturation_max_appends_per_ell < 0 ||
        !detail::valid_certification_request(options.requested_certification) ||
        (options.requested_certification == CertificationMode::proven &&
         !detail::order_has_quadratic_source_data(order))) {
        return false;
    }

    ClassGroupContext candidate(order);
    candidate.set_diagnostics(active_diagnostics);
    const bool strict_transaction =
            detail::uses_class_unit_kernel(
                    class_unit_transaction_context_);
    SILEX_PROFILE_EVENT(active_diagnostics, DiagnosticsModule::class_group,
                        "class_group.build_factor_base");
    if (!candidate.is_defined() ||
        !candidate.build_search_factor_base_(
                factor_base_bound, strict_transaction,
                strict_transaction
                        ? detail::grh_norm_bounded_base_for(
                                  class_unit_transaction_context_, order,
                                  factor_base_bound)
                        : nullptr,
                class_unit_transaction_context_)) {
        return false;
    }
    // The strict build contains every prime ideal of norm at most
    // factor_base_bound (inert primes included, both primes of a split
    // pair).  Under a grh policy that bound is at least the GRH generation
    // bound, so record GRH-conditional generation for this base.  The
    // unconditional generation status is left as built.
    if (strict_transaction) {
        const detail::ClassUnitExecutionPolicy& policy =
                class_unit_transaction_context_->audit.policy;
        if (policy.selected &&
            policy.factor_base_bound ==
                    detail::NativeFactorBaseBoundStrategy::grh &&
            policy.factor_base ==
                    detail::NativeFactorBaseStrategy::norm_bounded &&
            !detail::ClassGroupCertificationAccess::
                    record_grh_factor_base_generation(
                            candidate,
                            flint::FmpzConstRef(
                                    policy.grh_generation_bound),
                            policy.grh_generation_basis)) {
            return false;
        }
    }

    detail::ClassGroupRelationOptions local_options = options;
    local_options.diagnostics = active_diagnostics;
    // reference class_group_ctx builds a tentative class-group presentation first;
    // unit-kernel continuation belongs to the _class_unit_group loop.
    local_options.target_relation_kernel_units = 0;
    // On the grh small-field attempt, rank-neutral relations stored below
    // full relation rank are left out of the relation cap, up to the
    // attempt's limit (relation_candidate.cpp, relation_left_out_of_cap).
    // The candidate's storage, and with it the limit and the count, passes
    // to this context below.
    if (class_unit_transaction_context_ != nullptr &&
        class_unit_transaction_context_
                        ->grh_small_field_rank_neutral_relation_limit > 0 &&
        !detail::ClassGroupRelationSearchAccess::
                set_rank_neutral_relation_limit(
                        candidate,
                        class_unit_transaction_context_
                                ->grh_small_field_rank_neutral_relation_limit)) {
        return false;
    }

    // Inside a grh class/unit transaction (its policy selected the grh
    // factor-base bound) the initial search runs the keep_nonduplicate
    // append's torsion-redundant pair test on fields of degree at most 3,
    // as the refill phase does.  The test is exact
    // (pair_relation_is_torsion_redundant): a dropped relation changes
    // neither the relation lattice nor the relation-kernel units modulo
    // torsion.  The mark is cleared when the search returns.
    const bool grh_pair_test =
            strict_transaction &&
            !detail::InitialPairRelationTestSeams::
                    initial_pair_test_disabled() &&
            class_unit_transaction_context_->audit.policy.selected &&
            class_unit_transaction_context_->audit.policy.factor_base_bound ==
                    detail::NativeFactorBaseBoundStrategy::grh;
    if (grh_pair_test && !candidate.ensure_private_storage_()) {
        return false;
    }
    bool route_ok = false;
    {
        const PairRelationPhaseMark initial_mark(
                grh_pair_test ? candidate.private_storage_.get() : nullptr);
        route_ok = candidate.run_lll_relation_route_(
                order, factor_base_bound, local_options, true, true);
    }
    if (!route_ok || !candidate.has_presentation()) {
        // Keep the cap that stopped the discarded candidate's search, if
        // any, so that the caller can name it.
        if (candidate.private_storage_ != nullptr &&
            candidate.private_storage_->lll_route_budget_cap !=
                    detail::RelationSearchBudgetCap::none &&
            ensure_private_storage_()) {
            private_storage_->lll_route_budget_cap =
                    candidate.private_storage_->lll_route_budget_cap;
        }
        return false;
    }

    swap(candidate);
    set_diagnostics(active_diagnostics);
    return true;
}

bool ClassGroupContext::extend_tentative_relations_(
        const Order& order,
        flint::FmpzConstRef factor_base_bound,
        const detail::ClassGroupRelationOptions& options) noexcept {
    const DiagnosticsContext* active_diagnostics =
            options.diagnostics != nullptr ? options.diagnostics : diagnostics_;
    SILEX_PROFILE_SCOPE(active_diagnostics, DiagnosticsModule::class_group,
                        "class_group.extend_tentative_relations");
    if (private_storage_ != nullptr) {
        private_storage_->lll_route_budget_cap =
                detail::RelationSearchBudgetCap::none;
    }
    if (!detail::order_has_parented_basis(order) || !order.is_maximal() ||
        !same_order_parent(parent(), &order) || !has_factor_base() ||
        !has_presentation() || options.coordinate_search_radius < 1 ||
        options.ideal_search_radius < 0 ||
        options.target_relation_kernel_units < 0 ||
        options.post_finite_refinement_phase_budget < 0 ||
        options.max_candidates < 0 || options.max_relations < 0 ||
        (options.relation_saturation_aux_prime_bound != 0 &&
         options.relation_saturation_aux_prime_bound < 2) ||
        options.relation_saturation_max_appends_per_ell < 0 ||
        options.extension_relation_target < 2 ||
        !detail::valid_certification_request(options.requested_certification)) {
        return false;
    }
    // The relation cap counts every relation of the context except
    // Galois images, so once it is reached no slice may run.
    if (detail::ClassGroupRelationSearchAccess::capped_relation_count(
                *this) >= options.max_relations) {
        if (ensure_private_storage_()) {
            private_storage_->lll_route_budget_cap =
                    detail::RelationSearchBudgetCap::max_relations;
        }
        return false;
    }

    detail::ClassGroupRelationOptions local_options = options;
    local_options.diagnostics = active_diagnostics;
    // Marks the refill phase for the keep_nonduplicate append's
    // torsion-redundant pair test (refill_relation_phase) when the caller
    // asks for it (refill_pair_torsion_skip, grh only), and restores the
    // previous mark on every exit.
    const PairRelationPhaseMark refill_mark(options.refill_pair_torsion_skip
                                              ? private_storage_.get()
                                              : nullptr);
    return run_lll_relation_route_(order, factor_base_bound, local_options,
                                     false, true, true) &&
           has_presentation();
}

bool ClassGroupContext::extend_lll_relation_slice_(
        const Order& order,
        flint::FmpzConstRef factor_base_bound,
        const detail::ClassGroupRelationOptions& options) noexcept {
    const DiagnosticsContext* active_diagnostics =
            options.diagnostics != nullptr ? options.diagnostics : diagnostics_;
    SILEX_PROFILE_SCOPE(active_diagnostics, DiagnosticsModule::class_group,
                        "class_group.extend_lll_relation_slice");
    if (!detail::order_has_parented_basis(order) || !order.is_maximal() ||
        !same_order_parent(parent(), &order) || !has_factor_base() ||
        !has_presentation() || options.coordinate_search_radius < 1 ||
        options.ideal_search_radius < 0 ||
        options.target_relation_kernel_units < 0 ||
        options.post_finite_refinement_phase_budget < 0 ||
        options.max_candidates < 0 || options.max_relations < 0 ||
        (options.relation_saturation_aux_prime_bound != 0 &&
         options.relation_saturation_aux_prime_bound < 2) ||
        options.relation_saturation_max_appends_per_ell < 0 ||
        options.extension_relation_target < 2 ||
        !detail::valid_certification_request(options.requested_certification)) {
        return false;
    }
    // The relation cap counts every relation of the context except
    // Galois images, so once it is reached no slice may run.
    if (detail::ClassGroupRelationSearchAccess::capped_relation_count(
                *this) >= options.max_relations) {
        detail::note_relation_search_budget_cap(
                class_unit_transaction_context_,
                detail::RelationSearchBudgetCap::max_relations);
        return false;
    }

    detail::ClassGroupRelationOptions local_options = options;
    local_options.diagnostics = active_diagnostics;
    // Source trace: reference `Clgp/Main_LLL.jl:
    // class_group_new_relations_via_lll` is invoked from
    // `_class_unit_group` independently of the relation-kernel target.  The
    // ported route uses `extension_only=true`, which keeps the same source
    // loop boundary and passes `WORD_MAX` to relation insertion so dependent
    // relation rows can become additional unit-kernel witnesses.
    return run_lll_relation_route_(order, factor_base_bound, local_options,
                                     false, true, true) &&
           has_presentation();
}


}  // namespace silex
